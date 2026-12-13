//! C ABI for scoped deduction contexts, automated proving (`PolySign`,
//! predicate decision), operator interchange / commutativity checks, branch
//! refinement, and integral analysis.

use std::os::raw::c_char;
use std::sync::Arc;

use serde::Deserialize;
use serde::Serialize;

use super::RssnConfig;
use super::RssnSession;
use super::RssnStatus;
use super::compute_error;
use super::fail;
use super::guard;
use super::term::borrow_session;
use super::term::resolve;
use super::text;
use super::to_c;
use crate::api::CommutativitySpec;
use crate::api::PredicateSpec;
use crate::deduction::BranchDecision;
use crate::deduction::Context;
use crate::deduction::CustomPredicateImplication;
use crate::deduction::Decision;
use crate::deduction::DominatedConvergenceCertificate;
use crate::deduction::ImproperLeibnizCertificate;
use crate::deduction::MonotoneConvergenceCertificate;
use crate::deduction::OperatorCommutativityCertificate;
use crate::deduction::PolySignWitness;
use crate::deduction::Predicate;
use crate::deduction::Rational;
use crate::deduction::Relation;
use crate::deduction::SchwarzSymmetryCertificate;
use crate::deduction::decide_branch;
use crate::deduction::prove_sparse_poly_sign;
use crate::rules::calculus::IntegrationDecision;

/// An opaque scoped deduction context (`rssn::deduction::Context`).
pub struct RssnContext(pub(crate) Context);

/// Creates an empty deduction context. Free with [`rssn_context_free`].
#[unsafe(no_mangle)]
pub extern "C" fn rssn_context_new() -> *mut RssnContext {
    Box::into_raw(Box::new(RssnContext(Context::default())))
}

/// Releases a deduction context. Null is ignored.
///
/// # Safety
/// `ctx` must be null or a pointer returned by [`rssn_context_new`] or
/// [`rssn_context_clone`] and not yet freed.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_free(ctx: *mut RssnContext) {
    if !ctx.is_null() {
        // SAFETY: allocated with `Box::into_raw` in `rssn_context_new` / `rssn_context_clone`.
        drop(unsafe { Box::from_raw(ctx) });
    }
}

/// Clones a deduction context. Returns null if `ctx` is null.
///
/// # Safety
/// `ctx` must be null or a valid live `RssnContext` pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_clone(ctx: *const RssnContext) -> *mut RssnContext {
    // SAFETY: caller contract.
    unsafe { ctx.as_ref() }.map_or(std::ptr::null_mut(), |c| {
        Box::into_raw(Box::new(RssnContext(c.0.clone())))
    })
}

/// Declares `name` as a real scalar in `ctx`.
///
/// # Safety
/// `ctx` must be a valid mutable `RssnContext` pointer; `name` must be a
/// NUL-terminated UTF-8 string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_assume_real(
    ctx: *mut RssnContext,
    name: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let Some(ctx) = (unsafe { ctx.as_mut() }) else {
            return fail(RssnStatus::NullArgument, "null context");
        };
        // SAFETY: caller contract.
        let Ok(name) = (unsafe { text(name) }) else {
            return RssnStatus::InvalidUtf8;
        };
        if name.trim().is_empty() {
            return fail(RssnStatus::InvalidArgument, "empty symbol name");
        }
        let next = std::mem::take(&mut ctx.0).with_real(name.trim());
        ctx.0 = next;
        RssnStatus::Ok
    })
}

/// Adds a scalar comparison `lhs <rel> rhs` (e.g. `"x"`, `">"`, `"0"`) to `ctx`.
///
/// # Safety
/// `ctx` must be a valid mutable `RssnContext` pointer; `lhs`, `rel`, `rhs` must
/// be NUL-terminated UTF-8 strings.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_assume_comparison(
    ctx: *mut RssnContext,
    lhs: *const c_char,
    rel: *const c_char,
    rhs: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let Some(ctx) = (unsafe { ctx.as_mut() }) else {
            return fail(RssnStatus::NullArgument, "null context");
        };
        // SAFETY: caller contract.
        let (lhs, rel, rhs) = match unsafe { (text(lhs), text(rel), text(rhs)) } {
            | (Ok(l), Ok(r), Ok(rhs)) => (l, r, rhs),
            | (Err(e), _, _) | (_, Err(e), _) | (_, _, Err(e)) => return e,
        };
        let spec = PredicateSpec {
            kind: "comparison".to_owned(),
            lhs: Some(lhs.to_owned()),
            rel: Some(rel.to_owned()),
            rhs: Some(rhs.to_owned()),
            ..PredicateSpec::default()
        };
        let pred = match spec.to_predicate() {
            | Ok(p) => p,
            | Err(e) => return compute_error(&e),
        };
        let Predicate::Comparison(cmp) = pred else {
            return fail(RssnStatus::InvalidArgument, "expected comparison predicate");
        };
        let next = std::mem::take(&mut ctx.0).assuming(cmp);
        ctx.0 = next;
        RssnStatus::Ok
    })
}

/// Adds an analytic regularity predicate (`kind` in `"c1"`, `"continuous"`,
/// `"measurable"`, `"nonnegative"`, `"absolutely_integrable"`) for `fn_name`.
///
/// # Safety
/// `ctx` must be a valid mutable `RssnContext` pointer; `kind` and `fn_name`
/// must be NUL-terminated UTF-8 strings.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_assume_analytic(
    ctx: *mut RssnContext,
    kind: *const c_char,
    fn_name: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let Some(ctx) = (unsafe { ctx.as_mut() }) else {
            return fail(RssnStatus::NullArgument, "null context");
        };
        // SAFETY: caller contract.
        let (kind, fn_name) = match unsafe { (text(kind), text(fn_name)) } {
            | (Ok(k), Ok(f)) => (k, f),
            | (Err(e), _) | (_, Err(e)) => return e,
        };
        let spec = PredicateSpec {
            kind: kind.to_owned(),
            name: Some(fn_name.to_owned()),
            ..PredicateSpec::default()
        };
        let pred = match spec.to_predicate() {
            | Ok(p) => p,
            | Err(e) => return compute_error(&e),
        };
        let next = std::mem::take(&mut ctx.0).assuming_predicate(pred);
        ctx.0 = next;
        RssnStatus::Ok
    })
}

/// Adds a custom predicate `pred_name(args...)` where `args_json` is a JSON
/// array of strings (or null for zero arguments).
///
/// # Safety
/// `ctx` must be a valid mutable `RssnContext` pointer; `pred_name` must be a
/// NUL-terminated UTF-8 string; `args_json` may be null or a NUL-terminated JSON
/// array of strings.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_assume_predicate(
    ctx: *mut RssnContext,
    pred_name: *const c_char,
    args_json: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let Some(ctx) = (unsafe { ctx.as_mut() }) else {
            return fail(RssnStatus::NullArgument, "null context");
        };
        // SAFETY: caller contract.
        let Ok(name) = (unsafe { text(pred_name) }) else {
            return RssnStatus::InvalidUtf8;
        };
        if name.trim().is_empty() {
            return fail(RssnStatus::InvalidArgument, "empty predicate name");
        }
        let args: Vec<String> = if args_json.is_null() {
            Vec::new()
        } else {
            // SAFETY: caller contract.
            let Ok(raw) = (unsafe { text(args_json) }) else {
                return RssnStatus::InvalidUtf8;
            };
            match serde_json::from_str(raw) {
                | Ok(v) => v,
                | Err(e) => {
                    return fail(RssnStatus::Parse, &format!("invalid args JSON: {e}"));
                },
            }
        };
        let pred = Predicate::Custom {
            name: Arc::from(name.trim()),
            args: args.into_iter().map(|s| Arc::from(s.trim())).collect(),
        };
        let next = std::mem::take(&mut ctx.0).assuming_predicate(pred);
        ctx.0 = next;
        RssnStatus::Ok
    })
}

/// Registers a custom predicate implication `premise => conclusion` in `ctx`.
/// Both `premise_json` and `conclusion_json` are JSON [`PredicateSpec`] objects.
///
/// # Safety
/// `ctx` must be a valid mutable `RssnContext` pointer; `rule_name`,
/// `premise_json`, and `conclusion_json` must be NUL-terminated UTF-8 strings.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_add_implication(
    ctx: *mut RssnContext,
    rule_name: *const c_char,
    premise_json: *const c_char,
    conclusion_json: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let Some(ctx) = (unsafe { ctx.as_mut() }) else {
            return fail(RssnStatus::NullArgument, "null context");
        };
        // SAFETY: caller contract.
        let (rule_name, p_raw, c_raw) =
            match unsafe { (text(rule_name), text(premise_json), text(conclusion_json)) } {
                | (Ok(r), Ok(p), Ok(c)) => (r, p, c),
                | (Err(e), _, _) | (_, Err(e), _) | (_, _, Err(e)) => return e,
            };
        let p_spec: PredicateSpec = match serde_json::from_str(p_raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid premise JSON: {e}")),
        };
        let c_spec: PredicateSpec = match serde_json::from_str(c_raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid conclusion JSON: {e}")),
        };
        let premise = match p_spec.to_predicate() {
            | Ok(p) => p,
            | Err(e) => return compute_error(&e),
        };
        let conclusion = match c_spec.to_predicate() {
            | Ok(c) => c,
            | Err(e) => return compute_error(&e),
        };
        let next = std::mem::take(&mut ctx.0).with_implication(CustomPredicateImplication {
            rule_name: Arc::from(rule_name.trim()),
            premise,
            conclusion,
        });
        ctx.0 = next;
        RssnStatus::Ok
    })
}

/// Registers a custom commutativity axiom in `ctx` from a JSON [`CommutativitySpec`].
///
/// # Safety
/// `ctx` must be a valid mutable `RssnContext` pointer; `axiom_json` must be a
/// NUL-terminated UTF-8 JSON string.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_context_add_commutativity_axiom(
    ctx: *mut RssnContext,
    axiom_json: *const c_char,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let Some(ctx) = (unsafe { ctx.as_mut() }) else {
            return fail(RssnStatus::NullArgument, "null context");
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
        let next = std::mem::take(&mut ctx.0).with_commutativity_axiom(axiom);
        ctx.0 = next;
        RssnStatus::Ok
    })
}

/// Attaches a deduction context to `config` (cloning the `Context`).
///
/// # Safety
/// `config` must be a valid mutable `RssnConfig` pointer and `ctx` a valid live
/// `RssnContext` pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_config_set_context(
    config: *mut RssnConfig,
    ctx: *const RssnContext,
) -> RssnStatus {
    guard(|| {
        // SAFETY: caller contract.
        let (Some(config), Some(ctx)) = (unsafe { (config.as_mut(), ctx.as_ref()) }) else {
            return fail(RssnStatus::NullArgument, "null config or context");
        };
        config.0 = config.0.clone().with_deduction(ctx.0.clone());
        RssnStatus::Ok
    })
}

#[derive(Deserialize)]
struct PolyTermJson {
    exponents: Vec<(u32, u32)>,
    #[serde(default = "default_one")]
    num: i64,
    #[serde(default = "default_one")]
    den: i64,
}

const fn default_one() -> i64 {
    1
}

#[derive(Deserialize)]
struct PolyAssumptionJson {
    terms: Vec<PolyTermJson>,
    relation: String,
}

#[derive(Deserialize)]
struct PolySignRequestJson {
    terms: Vec<PolyTermJson>,
    num_vars: usize,
    relation: String,
    #[serde(default)]
    assumptions: Vec<PolyAssumptionJson>,
}

#[derive(Serialize)]
struct PolySignResponseJson {
    proven: bool,
    strategy: String,
    witness: Option<String>,
    counterexample: Option<String>,
    diagnostic: Option<String>,
}

type PolynomialTerm = (Vec<(u32, u32)>, Rational);

fn parse_poly_terms(terms: &[PolyTermJson]) -> Result<Vec<PolynomialTerm>, RssnStatus> {
    let mut out = Vec::with_capacity(terms.len());
    for t in terms {
        if t.den == 0 {
            return Err(fail(
                RssnStatus::InvalidArgument,
                "zero denominator in polynomial term",
            ));
        }
        out.push((
            t.exponents.clone(),
            Rational::new(t.num.into(), t.den.into()),
        ));
    }
    Ok(out)
}

fn parse_rel_str(rel: &str) -> Result<Relation, RssnStatus> {
    match rel.trim() {
        | "==" | "eq" => Ok(Relation::Eq),
        | "!=" | "ne" => Ok(Relation::Ne),
        | "<" | "lt" => Ok(Relation::Lt),
        | "<=" | "le" => Ok(Relation::Le),
        | ">" | "gt" => Ok(Relation::Gt),
        | ">=" | "ge" => Ok(Relation::Ge),
        | other => {
            Err(fail(
                RssnStatus::Parse,
                &format!("unknown relation `{other}`"),
            ))
        },
    }
}

/// Proves or refutes a sparse polynomial sign inequality (`PolySign` SOS + CAD)
/// described by `request_json` and writes a JSON result into `*out_json`
/// (free with `rssn_string_free`).
///
/// # Safety
/// `request_json` must be a NUL-terminated UTF-8 string and `out_json` a valid
/// output pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_prove_poly_sign_json(
    request_json: *const c_char,
    out_json: *mut *mut c_char,
) -> RssnStatus {
    guard(|| {
        if out_json.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let Ok(raw) = (unsafe { text(request_json) }) else {
            return RssnStatus::InvalidUtf8;
        };
        let req: PolySignRequestJson = match serde_json::from_str(raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid PolySign JSON: {e}")),
        };
        let poly = match parse_poly_terms(&req.terms) {
            | Ok(p) => p,
            | Err(status) => return status,
        };
        let rel = match parse_rel_str(&req.relation) {
            | Ok(r) => r,
            | Err(status) => return status,
        };
        let mut assumptions = Vec::with_capacity(req.assumptions.len());
        for a in &req.assumptions {
            let terms = match parse_poly_terms(&a.terms) {
                | Ok(t) => t,
                | Err(status) => return status,
            };
            let a_rel = match parse_rel_str(&a.relation) {
                | Ok(r) => r,
                | Err(status) => return status,
            };
            assumptions.push((terms, a_rel));
        }
        let resp = match prove_sparse_poly_sign(&poly, req.num_vars, &assumptions, rel) {
            | Ok(w) => {
                let strategy = match &w {
                    | PolySignWitness::Sos { .. } => "SOS",
                    | PolySignWitness::CadCells { .. } => "CAD",
                };
                PolySignResponseJson {
                    proven: true,
                    strategy: strategy.to_owned(),
                    witness: Some(format!("{w:?}")),
                    counterexample: None,
                    diagnostic: None,
                }
            },
            | Err(diag) => {
                PolySignResponseJson {
                    proven: false,
                    strategy: diag.attempted.join(", "),
                    witness: None,
                    counterexample: diag.counterexample.clone(),
                    diagnostic: Some(diag.to_string()),
                }
            },
        };
        let Ok(json) = serde_json::to_string(&resp) else {
            return fail(RssnStatus::Panic, "failed to serialize PolySign response");
        };
        // SAFETY: `out_json` is non-null by check above.
        unsafe { *out_json = to_c(json) };
        RssnStatus::Ok
    })
}

#[derive(Serialize)]
struct DecisionResponseJson {
    status: &'static str,
    certificate: Option<String>,
}

/// Decides a [`PredicateSpec`] (JSON) under `ctx` and writes a JSON result into
/// `*out_json` (`status` is `"Proven"`, `"Refuted"`, `"Inconsistent"`, or `"Unknown"`).
///
/// # Safety
/// `ctx` may be null (uses empty context); `pred_json` must be NUL-terminated UTF-8;
/// `out_json` must be a valid output pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_prove_predicate_json(
    ctx: *const RssnContext,
    pred_json: *const c_char,
    out_json: *mut *mut c_char,
) -> RssnStatus {
    guard(|| {
        if out_json.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let Ok(raw) = (unsafe { text(pred_json) }) else {
            return RssnStatus::InvalidUtf8;
        };
        let spec: PredicateSpec = match serde_json::from_str(raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid predicate JSON: {e}")),
        };
        let pred = match spec.to_predicate() {
            | Ok(p) => p,
            | Err(e) => return compute_error(&e),
        };
        let default_ctx = Context::default();
        // SAFETY: caller contract.
        let context = unsafe { ctx.as_ref() }.map_or(&default_ctx, |c| &c.0);
        let resp = match context.decide_predicate(&pred) {
            | Decision::Proven(c) => {
                DecisionResponseJson {
                    status: "Proven",
                    certificate: Some(format!("{c:?}")),
                }
            },
            | Decision::Refuted(c) => {
                DecisionResponseJson {
                    status: "Refuted",
                    certificate: Some(format!("{c:?}")),
                }
            },
            | Decision::Inconsistent(c) => {
                DecisionResponseJson {
                    status: "Inconsistent",
                    certificate: Some(format!("{c:?}")),
                }
            },
            | Decision::Unknown => {
                DecisionResponseJson {
                    status: "Unknown",
                    certificate: None,
                }
            },
        };
        let Ok(json) = serde_json::to_string(&resp) else {
            return fail(RssnStatus::Panic, "failed to serialize decision");
        };
        // SAFETY: `out_json` is non-null.
        unsafe { *out_json = to_c(json) };
        RssnStatus::Ok
    })
}

/// Checks a [`PredicateSpec`] as a branch condition under `ctx` and writes a JSON
/// `{"decision": "ProvenTrue" | "ProvenFalse" | "Undecided" | "Inconsistent"}`.
///
/// # Safety
/// `ctx` may be null; `pred_json` must be NUL-terminated UTF-8; `out_json` must
/// be a valid output pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_decide_branch_json(
    ctx: *const RssnContext,
    pred_json: *const c_char,
    out_json: *mut *mut c_char,
) -> RssnStatus {
    guard(|| {
        if out_json.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let Ok(raw) = (unsafe { text(pred_json) }) else {
            return RssnStatus::InvalidUtf8;
        };
        let spec: PredicateSpec = match serde_json::from_str(raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid predicate JSON: {e}")),
        };
        let pred = match spec.to_predicate() {
            | Ok(p) => p,
            | Err(e) => return compute_error(&e),
        };
        let default_ctx = Context::default();
        // SAFETY: caller contract.
        let context = unsafe { ctx.as_ref() }.map_or(&default_ctx, |c| &c.0);
        let decision = match decide_branch(context, &pred) {
            | BranchDecision::ProvenTrue(_) => "ProvenTrue",
            | BranchDecision::ProvenFalse(_) => "ProvenFalse",
            | BranchDecision::Undecided(_) => "Undecided",
        };
        let Ok(json) = serde_json::to_string(&serde_json::json!({ "decision": decision })) else {
            return fail(RssnStatus::Panic, "failed to serialize branch decision");
        };
        // SAFETY: `out_json` is non-null.
        unsafe { *out_json = to_c(json) };
        RssnStatus::Ok
    })
}

#[expect(
    clippy::struct_excessive_bools,
    reason = "Each JSON flag represents a separate proof premise in the published interchange schema."
)]
#[derive(Deserialize)]
struct InterchangeRequestJson {
    kind: String,
    #[serde(default)]
    function: String,
    #[serde(default)]
    var_a: String,
    #[serde(default)]
    var_b: String,
    #[serde(default)]
    dominator: String,
    #[serde(default)]
    measure: String,
    #[serde(default)]
    axiom: String,
    #[serde(default)]
    pointwise_converges: bool,
    #[serde(default)]
    dominated: bool,
    #[serde(default)]
    monotone: bool,
    #[serde(default)]
    improper_converges: bool,
    #[serde(default)]
    derivative_dominated: bool,
}

#[derive(Serialize)]
struct InterchangeResponseJson {
    verified: bool,
    description: Option<String>,
    missing_premises: Vec<String>,
    diagnostic: Option<String>,
}

/// Checks an operator commutativity / interchange certificate (`"schwarz"`, `"dct"`,
/// `"mct"`, `"improper_leibniz"`, or `"custom"`) against `ctx` and writes JSON to
/// `*out_json`.
///
/// # Safety
/// `ctx` may be null; `request_json` must be NUL-terminated UTF-8; `out_json` must
/// be a valid output pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_check_interchange_json(
    ctx: *const RssnContext,
    request_json: *const c_char,
    out_json: *mut *mut c_char,
) -> RssnStatus {
    guard(|| {
        if out_json.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let Ok(raw) = (unsafe { text(request_json) }) else {
            return RssnStatus::InvalidUtf8;
        };
        let req: InterchangeRequestJson = match serde_json::from_str(raw) {
            | Ok(v) => v,
            | Err(e) => return fail(RssnStatus::Parse, &format!("invalid interchange JSON: {e}")),
        };
        let default_ctx = Context::default();
        // SAFETY: caller contract.
        let context = unsafe { ctx.as_ref() }.map_or(&default_ctx, |c| &c.0);
        let result: Result<OperatorCommutativityCertificate, _> = match req
            .kind
            .trim()
            .to_ascii_lowercase()
            .as_str()
        {
            | "schwarz" => {
                SchwarzSymmetryCertificate::check(context, &req.function, &req.var_a, &req.var_b)
                    .map(OperatorCommutativityCertificate::Schwarz)
            },
            | "dct" | "dominated_convergence" => {
                DominatedConvergenceCertificate::check(
                    context,
                    &req.function,
                    &req.dominator,
                    &req.measure,
                    req.pointwise_converges,
                    req.dominated,
                )
                .map(OperatorCommutativityCertificate::DominatedConvergence)
            },
            | "mct" | "monotone_convergence" => {
                MonotoneConvergenceCertificate::check(
                    context,
                    &req.function,
                    &req.measure,
                    req.monotone,
                )
                .map(OperatorCommutativityCertificate::MonotoneConvergence)
            },
            | "improper_leibniz" => {
                ImproperLeibnizCertificate::check(
                    context,
                    &req.function,
                    &req.var_a,
                    &req.var_b,
                    req.improper_converges,
                    req.derivative_dominated,
                )
                .map(OperatorCommutativityCertificate::ImproperLeibniz)
            },
            | "custom" => OperatorCommutativityCertificate::check_custom(context, &req.axiom),
            | other => {
                return fail(
                    RssnStatus::InvalidArgument,
                    &format!("unknown interchange kind `{other}`"),
                );
            },
        };
        let resp = match result {
            | Ok(cert) => {
                InterchangeResponseJson {
                    verified: true,
                    description: Some(cert.description()),
                    missing_premises: Vec::new(),
                    diagnostic: None,
                }
            },
            | Err(diag) => {
                InterchangeResponseJson {
                    verified: false,
                    description: None,
                    missing_premises: diag
                        .minimal_missing_premises
                        .iter()
                        .map(|p| format!("{p:?}"))
                        .collect(),
                    diagnostic: Some(diag.to_string()),
                }
            },
        };
        let Ok(json) = serde_json::to_string(&resp) else {
            return fail(
                RssnStatus::Panic,
                "failed to serialize interchange response",
            );
        };
        // SAFETY: `out_json` is non-null.
        unsafe { *out_json = to_c(json) };
        RssnStatus::Ok
    })
}

/// Runs `Session::analyze_integral` on `term` with respect to `var` under `config`
/// and writes a JSON summary into `*out_json`.
///
/// # Safety
/// `session` must be a live session; `config` may be null (uses default config);
/// `out_json` must be a valid output pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_analyze_integral_json(
    session: *const RssnSession,
    term: u32,
    var: u32,
    config: *const RssnConfig,
    out_json: *mut *mut c_char,
) -> RssnStatus {
    guard(|| {
        if out_json.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let session = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        let input = match resolve(session, term) {
            | Ok(t) => t,
            | Err(e) => return e,
        };
        let variable = match resolve(session, var) {
            | Ok(t) => t,
            | Err(e) => return e,
        };
        let default_cfg = crate::api::Config::new();
        // SAFETY: caller contract.
        let cfg = unsafe { config.as_ref() }.map_or(&default_cfg, |c| &c.0);
        let decision = match session.analyze_integral(input, variable, cfg) {
            | Ok(d) => d,
            | Err(e) => return compute_error(&e),
        };
        let payload = match decision {
            | IntegrationDecision::Solved { primitive, kind } => {
                serde_json::json!({
                    "status": "Solved",
                    "primitive": primitive.to_string(),
                    "method": format!("{kind:?}"),
                })
            },
            | IntegrationDecision::Partial { primitive, residual } => {
                serde_json::json!({
                    "status": "Partial",
                    "primitive": primitive.to_string(),
                    "residual": residual.to_string(),
                })
            },
            | IntegrationDecision::ProvenObstruction { scope, .. } => {
                serde_json::json!({
                    "status": "Obstruction",
                    "scope": format!("{scope:?}"),
                })
            },
            | IntegrationDecision::Unknown { reason } => {
                serde_json::json!({
                    "status": "Unknown",
                    "reason": format!("{reason:?}"),
                })
            },
        };
        let Ok(json) = serde_json::to_string(&payload) else {
            return fail(RssnStatus::Panic, "failed to serialize integral analysis");
        };
        // SAFETY: `out_json` is non-null.
        unsafe { *out_json = to_c(json) };
        RssnStatus::Ok
    })
}

/// Checks whether a formal calculus term's operator interchange is justified under
/// `ctx` (`Session::explain_interchange`) and writes JSON into `*out_json`.
///
/// # Safety
/// `session` must be a live session; `ctx` may be null; `out_json` must be a
/// valid output pointer.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rssn_explain_interchange_json(
    session: *const RssnSession,
    term: u32,
    ctx: *const RssnContext,
    out_json: *mut *mut c_char,
) -> RssnStatus {
    guard(|| {
        if out_json.is_null() {
            return fail(RssnStatus::NullArgument, "null output pointer");
        }
        // SAFETY: caller contract.
        let session = match unsafe { borrow_session(session) } {
            | Ok(s) => s,
            | Err(e) => return e,
        };
        let input = match resolve(session, term) {
            | Ok(t) => t,
            | Err(e) => return e,
        };
        let default_ctx = Context::default();
        // SAFETY: caller contract.
        let context = unsafe { ctx.as_ref() }.map_or(&default_ctx, |c| &c.0);
        let cfg = crate::api::Config::new().with_deduction(context.clone());
        let decision = match session.explain_integral_interchange(input, &cfg) {
            | Ok(d) => d,
            | Err(e) => return compute_error(&e),
        };
        let explanation = format!("{decision:?}");
        let recognized =
            !explanation.starts_with("NotInterchange") && !explanation.starts_with("Unsupported");
        let payload = serde_json::json!({
            "recognized": recognized,
            "explanation": explanation,
        });
        let Ok(json) = serde_json::to_string(&payload) else {
            return fail(
                RssnStatus::Panic,
                "failed to serialize interchange explanation",
            );
        };
        // SAFETY: `out_json` is non-null.
        unsafe { *out_json = to_c(json) };
        RssnStatus::Ok
    })
}
