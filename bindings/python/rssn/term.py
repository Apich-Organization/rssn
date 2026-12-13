"""Terms: handles into a session's expression graph."""

from __future__ import annotations

import ctypes
from fractions import Fraction
from typing import TYPE_CHECKING, Any

from . import _ffi
from .errors import RssnError, Status, check, sentinel_error

if TYPE_CHECKING:  # pragma: no cover
    from .answer import Answer
    from .config import Config
    from .session import Session

__all__ = ["Term", "coerce"]


class Term:
    """A node of a :class:`~rssn.session.Session` graph.

    A term is a `uint32_t` handle valid for the session that minted it; the
    session owns it and releases it with itself. Terms are immutable values:
    `x * x` makes a new node, it does not change `x`.

    Operators are *requests*, not results. `rssn.diff(f, x)` returns the
    unevaluated derivative; :meth:`compute` reduces it::

        >>> import rssn
        >>> s = rssn.Session()
        >>> x = s.sym("x")
        >>> str(rssn.diff(rssn.sin(x) * rssn.cos(x), x))
        'diff(sin(x)*cos(x), x)'
        >>> s.compute(rssn.diff(rssn.sin(x) * rssn.cos(x), x)).text
        'cos(2*x)'
    """

    __slots__ = ("_session", "_handle")

    def __init__(self, session: "Session", handle: int, status: Status = Status.UNKNOWN_OPERATOR) -> None:
        if handle == _ffi.RSSN_NO_TERM:
            raise sentinel_error(status, "no term")
        self._session = session
        self._handle = int(handle)

    # -- identity ---------------------------------------------------------
    @property
    def session(self) -> "Session":
        """The session that owns this handle."""
        return self._session

    @property
    def handle(self) -> int:
        """The raw `uint32_t` handle."""
        return self._handle

    def __repr__(self) -> str:
        return f"<Term {self._handle} {self.text!r}>"

    def __str__(self) -> str:
        return self.text

    def __eq__(self, other: object) -> bool:
        if isinstance(other, Term):
            return self._handle == other._handle and self._session is other._session
        return NotImplemented

    def __hash__(self) -> int:
        return hash((id(self._session), self._handle))

    def to_bytes(self) -> bytes:
        """Return the exact bytes stored by ``lit(bytes)``, including zero bytes."""
        reader = getattr(_ffi.library(), "rssn_term_to_bytes", None)
        if reader is None:
            raise RssnError(Status.INVALID_ARGUMENT, "this library lacks binary literals")
        out = ctypes.c_void_p()
        size = ctypes.c_size_t()
        check(reader(self._ptr(), self._handle, ctypes.byref(out), ctypes.byref(size)))
        return _ffi.take_bytes(out.value, size.value)

    # -- renderings -------------------------------------------------------
    @property
    def text(self) -> str:
        """The term as infix text, parseable by :meth:`Session.parse`."""
        return _ffi.take_string(_ffi.library().rssn_term_to_string(self._ptr(), self._handle))

    @property
    def latex(self) -> str:
        """The term as LaTeX math."""
        return _ffi.take_string(_ffi.library().rssn_term_to_latex(self._ptr(), self._handle))

    @property
    def typst(self) -> str:
        """The term as Typst math."""
        return _ffi.take_string(_ffi.library().rssn_term_to_typst(self._ptr(), self._handle))

    @property
    def pretty(self) -> str:
        """The term as a multi-line Unicode drawing."""
        return _ffi.take_string(_ffi.library().rssn_term_to_pretty(self._ptr(), self._handle))

    # -- values -----------------------------------------------------------
    @property
    def value(self) -> float | None:
        """The value of a literal number, or `None` for a symbolic term."""
        out = ctypes.c_double()
        code = _ffi.library().rssn_term_to_f64(self._ptr(), self._handle, ctypes.byref(out))
        if int(code) == int(Status.OK):
            return out.value
        if int(code) == int(Status.NO_VALUE):
            return None
        raise RssnError(Status(int(code)), _ffi.last_error())

    def tensor(self) -> Any:
        """A dense `f64` extraction of a list term as nested Python lists.

        A scalar term gives a `float`. Use :meth:`to_numpy` for a
        `numpy.ndarray`.
        """
        tensor = _ffi.RssnTensor()
        check(_ffi.library().rssn_term_tensor_data(self._ptr(), self._handle, ctypes.byref(tensor)))
        return _ffi.take_tensor(tensor, as_numpy=False)

    def to_numpy(self) -> Any:
        """A dense `f64` extraction of a list term as a `numpy.ndarray`."""
        tensor = _ffi.RssnTensor()
        check(_ffi.library().rssn_term_tensor_data(self._ptr(), self._handle, ctypes.byref(tensor)))
        return _ffi.take_tensor(tensor, as_numpy=True)

    # -- computation ------------------------------------------------------
    def compute(self, config: "Config | None" = None) -> "Answer":
        """Reduce this term to the target of `config` (symbolic by default)."""
        return self._session.compute(self, config)

    def simplify(self) -> "Answer":
        """Reduce this term with the default symbolic configuration."""
        return self._session.compute(self)

    def eval(self, **bindings: float) -> float:
        """Evaluate numerically without running any rule."""
        return self._session.eval(self, bindings)

    def to_float(self) -> float:
        """The numeric value of the term, computing it if necessary."""
        value = self.value
        if value is not None:
            return value
        answer = self.compute(self._session._default_numeric_config())
        if answer.value is None:
            raise RssnError(Status.NOT_NUMERIC, f"{self.text!r} has no numeric value")
        return answer.value

    def __float__(self) -> float:
        return self.to_float()

    # -- arithmetic, as requests ------------------------------------------
    def __add__(self, other: Any) -> "Term":
        return self._session.apply("add", self, other)

    def __radd__(self, other: Any) -> "Term":
        return self._session.apply("add", other, self)

    def __sub__(self, other: Any) -> "Term":
        return self._session.apply("sub", self, other)

    def __rsub__(self, other: Any) -> "Term":
        return self._session.apply("sub", other, self)

    def __mul__(self, other: Any) -> "Term":
        return self._session.apply("mul", self, other)

    def __rmul__(self, other: Any) -> "Term":
        return self._session.apply("mul", other, self)

    def __truediv__(self, other: Any) -> "Term":
        return self._session.apply("divide", self, other)

    def __rtruediv__(self, other: Any) -> "Term":
        return self._session.apply("divide", other, self)

    def __pow__(self, other: Any, modulo: Any = None) -> "Term":
        if modulo is not None:
            return NotImplemented
        return self._session.apply("pow", self, other)

    def __rpow__(self, other: Any) -> "Term":
        return self._session.apply("pow", other, self)

    def __neg__(self) -> "Term":
        return self._session.apply("neg", self)

    def __pos__(self) -> "Term":
        return self

    def __abs__(self) -> "Term":
        return self._session.apply("abs", self)

    # -- helpers ----------------------------------------------------------
    # `sub`, `neg` and `divide` are the engine's named forms; it rewrites them
    # to `add(a, mul(-1, b))` and `mul(a, pow(b, -1))` at its normalize step and
    # prints both spellings the same way. The arithmetic quotient is `divide`
    # because `div` is the divergence of a vector field.
    def _ptr(self) -> int:
        return self._session.ptr

    def _handle_of(self, value: Any) -> int:
        return coerce(value, self._session)


def coerce(value: Any, session: "Session") -> int:
    """A term handle for `value` in `session`.

    `Term` handles must belong to `session`. Numbers become exact integers or
    floats, `Fraction` becomes an exact rational, and `str` is parsed as infix
    text (so `"x"` is the symbol `x`). Lists and tuples become list terms.
    """
    if isinstance(value, Term):
        if value._session is not session:
            raise ValueError("term belongs to another session")
        return value._handle
    if isinstance(value, bool):
        return session.apply("true" if value else "false").handle
    if isinstance(value, int):
        return session.int(value).handle
    if isinstance(value, Fraction):
        return session.rational(value.numerator, value.denominator).handle
    if isinstance(value, float):
        return session.float(value).handle
    if isinstance(value, (list, tuple)):
        return session.apply("list", *value).handle
    if isinstance(value, str):
        return session.parse(value).handle
    # numpy scalars and anything else with __float__
    if hasattr(value, "item"):
        item = value.item()
        if isinstance(item, (int, float)):
            return coerce(item, session)
    raise TypeError(f"cannot use {type(value).__name__} as a term")
