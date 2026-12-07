"""Idiomatic Python wrappers for RSSN's proof system, PolySign, operator
interchange checks, branch reasoning, and open operator/axiom registration.
"""

from __future__ import annotations

import contextlib
import ctypes
import json
from dataclasses import dataclass, field
from typing import Any, Callable, Iterable

from . import _ffi
from .errors import check


def _take_json_string(out_ptr: ctypes.c_void_p) -> dict[str, Any]:
    if not out_ptr.value:
        return {}
    raw = ctypes.cast(out_ptr.value, ctypes.c_char_p).value or b"{}"
    _ffi.library().rssn_string_free(out_ptr)
    return json.loads(raw.decode("utf-8"))


@dataclass
class OperatorSpec:
    """Declarative specification for registering a new open operator."""

    name: str
    arity: int | None = None
    min_arity: int | None = None
    max_arity: int | None = None
    flags: list[str] = field(default_factory=list)
    on_reals_facts: int = 0
    always_facts: int = 0
    doc: str | None = None
    rewrites: list[str] = field(default_factory=list)

    def to_dict(self) -> dict[str, Any]:
        payload: dict[str, Any] = {
            "name": self.name,
            "flags": list(self.flags),
            "on_reals_facts": int(self.on_reals_facts),
            "always_facts": int(self.always_facts),
            "rewrites": list(self.rewrites),
        }
        if self.arity is not None:
            payload["arity"] = self.arity
        if self.min_arity is not None:
            payload["min_arity"] = self.min_arity
        if self.max_arity is not None:
            payload["max_arity"] = self.max_arity
        if self.doc is not None:
            payload["doc"] = self.doc
        return payload


class ProofContext:
    """An owned `RssnContext` holding scoped assumptions, predicates,
    implication rules, and custom commutativity axioms.
    """

    __slots__ = ("_ptr",)

    def __init__(self, _ptr: int | None = None) -> None:
        if _ptr is None:
            pointer = _ffi.library().rssn_context_new()
            if not pointer:
                raise MemoryError(f"rssn_context_new failed: {_ffi.last_error()}")
            self._ptr = pointer
        else:
            self._ptr = _ptr

    @property
    def ptr(self) -> int:
        if not self._ptr:
            raise RuntimeError("this ProofContext has been closed")
        return self._ptr

    def close(self) -> None:
        if self._ptr:
            _ffi.library().rssn_context_free(ctypes.c_void_p(self._ptr))
            self._ptr = 0

    def clone(self) -> "ProofContext":
        pointer = _ffi.library().rssn_context_clone(ctypes.c_void_p(self.ptr))
        if not pointer:
            raise MemoryError("rssn_context_clone failed")
        return ProofContext(_ptr=pointer)

    def __enter__(self) -> "ProofContext":
        return self

    def __exit__(self, *exc_info) -> None:
        self.close()

    def __del__(self) -> None:
        try:
            self.close()
        except Exception:
            pass

    def assume_real(self, name: str) -> "ProofContext":
        check(
            _ffi.library().rssn_context_assume_real(
                ctypes.c_void_p(self.ptr), _ffi.c_string(name)
            )
        )
        return self

    def assume_comparison(self, lhs: str, rel: str, rhs: str | int) -> "ProofContext":
        check(
            _ffi.library().rssn_context_assume_comparison(
                ctypes.c_void_p(self.ptr),
                _ffi.c_string(lhs),
                _ffi.c_string(rel),
                _ffi.c_string(str(rhs)),
            )
        )
        return self

    def assume_analytic(self, kind: str, fn_name: str) -> "ProofContext":
        check(
            _ffi.library().rssn_context_assume_analytic(
                ctypes.c_void_p(self.ptr),
                _ffi.c_string(kind),
                _ffi.c_string(fn_name),
            )
        )
        return self

    def assume_predicate(self, name: str, *args: str) -> "ProofContext":
        args_json = json.dumps(list(args))
        check(
            _ffi.library().rssn_context_assume_predicate(
                ctypes.c_void_p(self.ptr),
                _ffi.c_string(name),
                _ffi.c_string(args_json),
            )
        )
        return self

    def add_implication(
        self, rule_name: str, premise: dict[str, Any], conclusion: dict[str, Any]
    ) -> "ProofContext":
        check(
            _ffi.library().rssn_context_add_implication(
                ctypes.c_void_p(self.ptr),
                _ffi.c_string(rule_name),
                _ffi.c_string(json.dumps(premise)),
                _ffi.c_string(json.dumps(conclusion)),
            )
        )
        return self

    def add_commutativity_axiom(
        self,
        name: str,
        outer_op: str,
        inner_op: str,
        required_predicates: Iterable[dict[str, Any]] = (),
    ) -> "ProofContext":
        payload = {
            "name": name,
            "outer_op": outer_op,
            "inner_op": inner_op,
            "required_predicates": list(required_predicates),
        }
        check(
            _ffi.library().rssn_context_add_commutativity_axiom(
                ctypes.c_void_p(self.ptr), _ffi.c_string(json.dumps(payload))
            )
        )
        return self

    def prove_predicate(self, predicate: dict[str, Any]) -> dict[str, Any]:
        out = ctypes.c_void_p()
        check(
            _ffi.library().rssn_prove_predicate_json(
                ctypes.c_void_p(self.ptr),
                _ffi.c_string(json.dumps(predicate)),
                ctypes.byref(out),
            )
        )
        return _take_json_string(out)

    def decide_branch(self, predicate: dict[str, Any]) -> str:
        out = ctypes.c_void_p()
        check(
            _ffi.library().rssn_decide_branch_json(
                ctypes.c_void_p(self.ptr),
                _ffi.c_string(json.dumps(predicate)),
                ctypes.byref(out),
            )
        )
        return _take_json_string(out)["decision"]

    def check_interchange(self, kind: str, **kwargs: Any) -> dict[str, Any]:
        payload = {"kind": kind, **kwargs}
        out = ctypes.c_void_p()
        check(
            _ffi.library().rssn_check_interchange_json(
                ctypes.c_void_p(self.ptr),
                _ffi.c_string(json.dumps(payload)),
                ctypes.byref(out),
            )
        )
        return _take_json_string(out)


def prove_poly_sign(
    terms: Iterable[dict[str, Any]],
    num_vars: int,
    relation: str = ">",
    assumptions: Iterable[dict[str, Any]] = (),
) -> dict[str, Any]:
    """Prove or refute a sparse polynomial inequality via SOS + CAD."""
    payload = {
        "terms": list(terms),
        "num_vars": int(num_vars),
        "relation": relation,
        "assumptions": list(assumptions),
    }
    out = ctypes.c_void_p()
    check(
        _ffi.library().rssn_prove_poly_sign_json(
            _ffi.c_string(json.dumps(payload)), ctypes.byref(out)
        )
    )
    return _take_json_string(out)


@contextlib.contextmanager
def assuming(ctx: ProofContext | None = None):
    """Context manager yielding a `ProofContext` (creating and closing one if omitted)."""
    if ctx is not None:
        yield ctx
        return
    created = ProofContext()
    try:
        yield created
    finally:
        created.close()


def register_operator(
    session,
    spec: OperatorSpec | dict[str, Any],
    fn: Callable[..., Any] | None = None,
    signature: dict[str, Any] | None = None,
) -> None:
    """Register an open operator on `session`, optionally backed by a Python callback."""
    payload = spec.to_dict() if isinstance(spec, OperatorSpec) else dict(spec)
    callback_cell = 0
    if fn is not None:
        from .callback import Callback

        if signature is None:
            arity = payload.get("arity") or 1
            signature = {"params": ["float"] * int(arity), "ret": "float"}
        cb = Callback(session, fn, signature=signature)
        # Keep callback alive for the session lifetime via session._registered_callbacks
        if not hasattr(session, "_registered_callbacks"):
            session._registered_callbacks = []
        session._registered_callbacks.append(cb)
        callback_cell = cb.cell
    check(
        _ffi.library().rssn_session_register_operator_json(
            ctypes.c_void_p(session.ptr),
            _ffi.c_string(json.dumps(payload)),
            ctypes.c_uint32(callback_cell),
        )
    )


def register_rewrites(session, rules: Iterable[str], tier: str = "normalize") -> None:
    """Register rewrite rules in `tier` (`"normalize"`, `"reduce"`, `"explore"`)."""
    check(
        _ffi.library().rssn_session_register_rewrites_json(
            ctypes.c_void_p(session.ptr),
            _ffi.c_string(tier),
            _ffi.c_string(json.dumps(list(rules))),
        )
    )


def register_commutativity(
    session,
    name: str,
    outer_op: str,
    inner_op: str,
    required_predicates: Iterable[dict[str, Any]] = (),
) -> None:
    """Install a TPK-certified commutativity axiom into `session`'s CERG."""
    payload = {
        "name": name,
        "outer_op": outer_op,
        "inner_op": inner_op,
        "required_predicates": list(required_predicates),
    }
    check(
        _ffi.library().rssn_session_register_commutativity_json(
            ctypes.c_void_p(session.ptr),
            _ffi.c_string(json.dumps(payload)),
        )
    )


def analyze_integral(session, term, var, config=None) -> dict[str, Any]:
    """Run `Session::analyze_integral` on `term` with respect to `var`."""
    t_handle = session.term(term).handle
    v_handle = session.term(var).handle
    cfg_ptr = ctypes.c_void_p(config.ptr) if config is not None else ctypes.c_void_p(0)
    out = ctypes.c_void_p()
    check(
        _ffi.library().rssn_analyze_integral_json(
            ctypes.c_void_p(session.ptr),
            ctypes.c_uint32(t_handle),
            ctypes.c_uint32(v_handle),
            cfg_ptr,
            ctypes.byref(out),
        )
    )
    return _take_json_string(out)


def explain_interchange(session, term, ctx: ProofContext | None = None) -> dict[str, Any]:
    """Explain whether a formal calculus term's interchange is justified under `ctx`."""
    t_handle = session.term(term).handle
    ctx_ptr = ctypes.c_void_p(ctx.ptr) if ctx is not None else ctypes.c_void_p(0)
    out = ctypes.c_void_p()
    check(
        _ffi.library().rssn_explain_interchange_json(
            ctypes.c_void_p(session.ptr),
            ctypes.c_uint32(t_handle),
            ctx_ptr,
            ctypes.byref(out),
        )
    )
    return _take_json_string(out)
