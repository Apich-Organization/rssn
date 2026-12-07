//! C ABI for open runtime registration of operators, rewrite rules, and
//! TPK-certified commutativity axioms on a [`RssnSession`].

use std::os::raw::c_char;
use std::sync::Arc;

use super::RssnSession;
use super::RssnStatus;
use super::compute_error;
use super::fail;
use super::guard;
use super::term::borrow_session;
use super::text;
use crate::api::CommutativitySpec;
use crate::api::OperatorSpec;
use crate::graph::Tier;
use crate::graph::op::EvalDyn;
use crate::kernel::call::CallCtx;
use crate::kernel::call::OpError;
use crate::kernel::value::Value;

struct FfiCallbackEvalDyn {
    callback_id: crate::kernel::value::CallbackRef,
    signature: crate::kernel::Signature,
}

impl EvalDyn for FfiCallbackEvalDyn {
    fn eval(
        &self,
        args: &[Value],
        ctx: &CallCtx<'_>,
    ) -> Result<Value, OpError> {
        ctx.invoke_callback(self.callback_id, args)
    }

    fn signature(&self) -> crate::kernel::Signature {
        self.signature.clone()
    }
}

/// Registers a new operator on `session` from a JSON [`OperatorSpec`].
///
/// If `callback_cell_id` is nonzero, it must refer to a live `Value::Function`
/// cell registered on `session` (via `rssn_callback_new`), which will be wired
/// as the operator's [`EvalDyn`] implementation.
///
/// # Safety
/// `session` must be a live session; `spec_json` must be NUL-terminated UTF-8.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_session_register_operator_json(
    session: *const RssnSession,
    spec_json: *const c_char,
    callback_cell_id: u32,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let Some(rssn_session) = (unsafe { session.as_ref() }) else {
            return fail(RssnStatus::NullArgument, "null session");
        };
        // SAFETY: caller contract.
        let Ok(raw) = (unsafe { text(spec_json) }) else {
            return RssnStatus::InvalidUtf8;
        };
        let spec: OperatorSpec = match serde_json::from_str(raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid operator JSON: {e}")),
        };
        let eval_dyn: Option<Arc<dyn EvalDyn>> = if callback_cell_id == 0 {
            None
        } else {
            let cb_ref = {
                let bank = rssn_session.values.borrow();
                match bank.get(callback_cell_id) {
                    | Some(Value::Function(cb)) => Some(*cb),
                    | Some(_) => {
                        return fail(
                            RssnStatus::InvalidArgument,
                            "callback_cell_id does not hold a Value::Function",
                        );
                    },
                    | None => {
                        return fail(
                            RssnStatus::InvalidArgument,
                            "callback_cell_id is not a live value cell",
                        );
                    },
                }
            };
            let signature = cb_ref
                .and_then(|id| {
                    rssn_session
                        .callbacks
                        .borrow()
                        .get(usize::try_from(id.0).unwrap_or(usize::MAX))
                        .map(|cb| cb.signature())
                })
                .unwrap_or_else(|| {
                    crate::kernel::Signature::scalars(
                        spec.arity.unwrap_or(1),
                        crate::kernel::TypeExpr::Float,
                    )
                });
            cb_ref.map(|callback_id| -> Arc<dyn EvalDyn> {
                Arc::new(FfiCallbackEvalDyn {
                    callback_id,
                    signature,
                })
            })
        };
        match rssn_session.session.register_operator_spec(&spec, eval_dyn) {
            | Ok(_) => RssnStatus::Ok,
            | Err(e) => compute_error(&e),
        }
    })
}

/// Registers rewrite rules (a JSON array of `"name: lhs => rhs"` strings) in
/// the specified `tier` (`"normalize"`, `"reduce"`, or `"explore"`).
///
/// # Safety
/// `session` must be a live session; `tier` and `rules_json` must be
/// NUL-terminated UTF-8 strings.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_session_register_rewrites_json(
    session: *const RssnSession,
    tier: *const c_char,
    rules_json: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let session = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        // SAFETY: caller contract.
        let (tier_str, raw) = match unsafe { (text(tier), text(rules_json)) } {
            | (Ok(t), Ok(r)) => (t, r),
            | (Err(e), _) | (_, Err(e)) => return e,
        };
        let tier = match tier_str.trim().to_ascii_lowercase().as_str() {
            | "normalize" => Tier::Normalize,
            | "reduce" => Tier::Reduce,
            | "explore" => Tier::Explore,
            | other => {
                return fail(
                    RssnStatus::InvalidArgument,
                    &format!("unknown rewrite tier `{other}`"),
                );
            },
        };
        let rules: Vec<String> = match serde_json::from_str(raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid rules JSON: {e}")),
        };
        let refs: Vec<&str> = rules.iter().map(String::as_str).collect();
        match session.register_rewrites_in_tier(tier, &refs) {
            | Ok(()) => RssnStatus::Ok,
            | Err(e) => compute_error(&e),
        }
    })
}

/// Installs a TPK-certified commutativity axiom (JSON [`CommutativitySpec`])
/// into `session`'s CERG via [`CertifiedKernelBridge`](crate::graph::CertifiedKernelBridge).
///
/// # Safety
/// `session` must be a live session; `axiom_json` must be NUL-terminated UTF-8.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_session_register_commutativity_json(
    session: *const RssnSession,
    axiom_json: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let session = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        // SAFETY: caller contract.
        let Ok(raw) = (unsafe { text(axiom_json) }) else {
            return RssnStatus::InvalidUtf8;
        };
        let spec: CommutativitySpec = match serde_json::from_str(raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid axiom JSON: {e}")),
        };
        let axiom = match spec.to_axiom() {
            | Ok(a) => a,
            | Err(e) => return compute_error(&e),
        };
        match session.register_commutativity_axiom(axiom) {
            | Ok(()) => RssnStatus::Ok,
            | Err(e) => compute_error(&e),
        }
    })
}
