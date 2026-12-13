"""The computation configuration: target, bindings, assumptions, dimensions."""

from __future__ import annotations

import ctypes
from enum import IntEnum, IntFlag

from . import _ffi
from .errors import check

__all__ = ["Assumption", "CancelToken", "Config", "DimensionMode"]


class Assumption(IntFlag):
    """The fact bits `rssn_config_assume` accepts.

    `POSITIVE` is `REAL | NONZERO | NONNEGATIVE` (7) and `NEGATIVE` is
    `REAL | NONZERO | NONPOSITIVE` (11), which is how the engine defines them.
    """

    REAL = 1
    NONZERO = 2
    NONNEGATIVE = 4
    NONPOSITIVE = 8
    INTEGER = 16

    POSITIVE = REAL | NONZERO | NONNEGATIVE
    NEGATIVE = REAL | NONZERO | NONPOSITIVE


class DimensionMode(IntEnum):
    """`rssn_config_dimension_mode`."""

    OFF = 0
    ADVISORY = 1
    STRICT = 2


_ASSUMPTION_WORDS = {
    "real": Assumption.REAL,
    "nonzero": Assumption.NONZERO,
    "nonnegative": Assumption.NONNEGATIVE,
    "nonpositive": Assumption.NONPOSITIVE,
    "integer": Assumption.INTEGER,
    "positive": Assumption.POSITIVE,
    "negative": Assumption.NEGATIVE,
}


def _facts(value) -> int:
    """An `Assumption`, an integer bit set, or a set of names as an int."""
    if isinstance(value, Assumption):
        return int(value)
    if isinstance(value, int):
        return value
    if isinstance(value, str):
        return int(_ASSUMPTION_WORDS[value.lower()])
    total = Assumption(0)
    for item in value:
        word = item.lower() if isinstance(item, str) else None
        total |= _ASSUMPTION_WORDS[word] if word else Assumption(item)
    return int(total)


class Config:
    """An owned `RssnConfig`.

    Every method mutates the configuration and returns `self`, so a target can
    be written in one expression::

        cfg = Config().numeric(1e-12).bind("x", 0.5).assume("n", Assumption.INTEGER)

    A `Config` is single-threaded, like the session it is used with, and is
    released by :meth:`close`, by the context manager, or when it is collected.
    """

    __slots__ = ("_ptr", "_target_explicit")

    def __init__(self) -> None:
        pointer = _ffi.library().rssn_config_new()
        if not pointer:
            raise MemoryError(f"rssn_config_new failed: {_ffi.last_error()}")
        self._ptr = pointer
        self._target_explicit = False

    # -- lifetime ---------------------------------------------------------
    @property
    def ptr(self) -> int:
        if not self._ptr:
            raise RuntimeError("this Config has been closed")
        return self._ptr

    def close(self) -> None:
        if self._ptr:
            _ffi.library().rssn_config_free(ctypes.c_void_p(self._ptr))
            self._ptr = 0

    def __enter__(self) -> "Config":
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:  # interpreter shutdown, missing library
            pass

    # -- target -----------------------------------------------------------
    def symbolic(self) -> "Config":
        """Ask for a closed form (the default)."""
        check(_ffi.library().rssn_config_symbolic(ctypes.c_void_p(self.ptr)))
        self._target_explicit = True
        return self

    def numeric(self, tolerance: float) -> "Config":
        """Ask for a numeric answer within `tolerance`."""
        check(_ffi.library().rssn_config_numeric(ctypes.c_void_p(self.ptr), float(tolerance)))
        self._target_explicit = True
        return self

    # -- environment ------------------------------------------------------
    def bind(self, name: str, value: float) -> "Config":
        """Bind the symbol `name` to `value` for numeric evaluation.

        If neither :meth:`numeric` nor :meth:`symbolic` has been called on this
        configuration yet, numeric evaluation with tolerance ``1e-12`` is
        enabled automatically.
        """
        check(
            _ffi.library().rssn_config_bind(
                ctypes.c_void_p(self.ptr), _ffi.c_string(name), float(value)
            )
        )
        if not self._target_explicit:
            check(_ffi.library().rssn_config_numeric(ctypes.c_void_p(self.ptr), 1e-12))
        return self

    def bind_all(self, bindings: dict[str, float]) -> "Config":
        for name, value in bindings.items():
            self.bind(name, value)
        return self

    def assume(self, name: str, facts) -> "Config":
        """Declare facts about `name`: an :class:`Assumption` or names such as `"positive"`."""
        check(
            _ffi.library().rssn_config_assume(
                ctypes.c_void_p(self.ptr), _ffi.c_string(name), ctypes.c_uint8(_facts(facts))
            )
        )
        return self

    def budget(self, max_iterations: int = 0, max_nodes: int = 0) -> "Config":
        """Limit outer iterations and set the node threshold for exploration.

        An iteration may run several reduction rounds. Reduction and cleanup
        can still add nodes. Zero keeps the corresponding setting.
        """
        check(
            _ffi.library().rssn_config_budget(
                ctypes.c_void_p(self.ptr), ctypes.c_size_t(max_iterations), ctypes.c_size_t(max_nodes)
            )
        )
        return self

    def time_limit_ms(self, ms: int) -> "Config":
        """Set the wall-clock time limit in milliseconds; zero clears it."""
        check(
            _ffi.library().rssn_config_time_limit_ms(
                ctypes.c_void_p(self.ptr), ctypes.c_uint64(ms)
            )
        )
        return self

    def cancel_token(self, token: "CancelToken | None") -> "Config":
        """Attach a cooperative cancellation token (or ``None`` to clear it)."""
        ptr = ctypes.c_void_p(token.ptr) if token is not None else ctypes.c_void_p(0)
        check(
            _ffi.library().rssn_config_cancel_token(
                ctypes.c_void_p(self.ptr), ptr
            )
        )
        return self

    # -- dimensions -------------------------------------------------------
    def dimension_mode(self, mode) -> "Config":
        """Set :class:`DimensionMode` (`"off"`, `"advisory"`, `"strict"` are accepted)."""
        if isinstance(mode, str):
            mode = DimensionMode[mode.upper()]
        check(
            _ffi.library().rssn_config_dimension_mode(
                ctypes.c_void_p(self.ptr), ctypes.c_uint8(int(mode))
            )
        )
        return self

    def bypass_dimensions(self) -> "Config":
        """Disable hard dimensional errors even in strict mode."""
        check(_ffi.library().rssn_config_bypass_dimensions(ctypes.c_void_p(self.ptr)))
        return self

    def dimension(self, symbol: str, text: str) -> "Config":
        """Declare the dimension of `symbol` as text (`"m/s"`, `"Length/Time"`, `"any"`)."""
        check(
            _ffi.library().rssn_config_dimension(
                ctypes.c_void_p(self.ptr), _ffi.c_string(symbol), _ffi.c_string(text)
            )
        )
        return self

    def define_base_dimension(self, name: str) -> "Config":
        """Register a base dimension the engine does not have (for example `"Currency"`)."""
        check(
            _ffi.library().rssn_config_define_base_dimension(
                ctypes.c_void_p(self.ptr), _ffi.c_string(name)
            )
        )
        return self

    def with_context(self, ctx) -> "Config":
        """Attach a :class:`~rssn.proof.ProofContext` to this configuration."""
        check(
            _ffi.library().rssn_config_set_context(
                ctypes.c_void_p(self.ptr), ctypes.c_void_p(ctx.ptr)
            )
        )
        return self

    def __repr__(self) -> str:
        return f"<Config {'closed' if not self._ptr else hex(self._ptr)}>"


class CancelToken:
    """Thread-safe cooperative cancellation token for :class:`Config`."""

    def __init__(self) -> None:
        self._ptr: int = _ffi.library().rssn_cancel_token_new()
        if not self._ptr:
            raise MemoryError("rssn_cancel_token_new returned null")

    def close(self) -> None:
        if self._ptr:
            _ffi.library().rssn_cancel_token_free(ctypes.c_void_p(self._ptr))
            self._ptr = 0

    def __del__(self) -> None:
        self.close()

    def __enter__(self) -> "CancelToken":
        return self

    def __exit__(self, *_: object) -> None:
        self.close()

    @property
    def ptr(self) -> int:
        if not self._ptr:
            raise ValueError("CancelToken is closed")
        return self._ptr

    def cancel(self) -> None:
        """Signal cancellation (safe to call from another thread)."""
        _ffi.library().rssn_cancel_token_cancel(ctypes.c_void_p(self.ptr))

    def reset(self) -> None:
        """Clear the cancellation flag so the token can be reused."""
        _ffi.library().rssn_cancel_token_reset(ctypes.c_void_p(self.ptr))

    @property
    def is_cancelled(self) -> bool:
        """Whether :meth:`cancel` has been called since creation or last :meth:`reset`."""
        return bool(_ffi.library().rssn_cancel_token_is_cancelled(ctypes.c_void_p(self.ptr)))

    def __repr__(self) -> str:
        return f"<CancelToken {'closed' if not self._ptr else hex(self._ptr)}>"
