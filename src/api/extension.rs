//! Declarative open extension API for registering operators, rewrite rules,
//! algebraic/sign facts, and TPK-certified commutativity axioms at runtime.

use std::sync::Arc;
use std::sync::atomic::AtomicU64;
use std::sync::atomic::Ordering;

use serde::Deserialize;
use serde::Serialize;

use super::ComputeError;
use super::Session;
use crate::deduction::AnalyticPredicate;
use crate::deduction::Comparison;
use crate::deduction::CustomCommutativityAxiom;
use crate::deduction::Judgment;
use crate::deduction::OperatorCommutativityCertificate;
use crate::deduction::Predicate;
use crate::deduction::ProofSupport;
use crate::deduction::Rational;
use crate::deduction::RealForm;
use crate::deduction::Relation;
use crate::graph::Arity;
use crate::graph::CertifiedDelta;
use crate::graph::CertifiedKernel;
use crate::graph::Env;
use crate::graph::Facts;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::OpDescriptor;
use crate::graph::OpFlags;
use crate::graph::OpId;
use crate::graph::Tier;
use crate::graph::op::EvalDyn;
use crate::kernel::DynamicReason;
use crate::kernel::OpError;
use crate::kernel::Signature;
use crate::kernel::TypeExpr;
use crate::kernel::plugin::SimplePlugin;

static EXT_COUNTER: AtomicU64 = AtomicU64::new(1);

fn next_ext_id() -> u64 {
    EXT_COUNTER.fetch_add(1, Ordering::Relaxed)
}

/// JSON-serializable specification for registering a new operator on [`Session`].
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct OperatorSpec {
    /// Operator symbol name.
    pub name: String,
    /// Fixed arity (takes precedence over `min_arity` / `max_arity` when set).
    #[serde(default)]
    pub arity: Option<usize>,
    /// Minimum arity for variadic operators when `arity` is `None`.
    #[serde(default)]
    pub min_arity: Option<usize>,
    /// Maximum arity for bounded-variadic operators when `arity` is `None`.
    #[serde(default)]
    pub max_arity: Option<usize>,
    /// Symbolic flags: `"commutative"`, `"associative"`, `"heavy"`, `"leaf"`,
    /// `"transparent"`, `"predicate"`, `"opaque_on_apply"`.
    #[serde(default)]
    pub flags: Vec<String>,
    /// `Facts` bitmask inferred when all arguments are real.
    #[serde(default)]
    pub on_reals_facts: u8,
    /// `Facts` bitmask that always holds for the operator's output.
    #[serde(default)]
    pub always_facts: u8,
    /// Optional documentation string for manifest/inspection.
    #[serde(default)]
    pub doc: Option<String>,
    /// Optional normalization rewrite rules (`"name: lhs => rhs"`).
    #[serde(default)]
    pub rewrites: Vec<String>,
}

/// JSON-serializable predicate specification used by FFI and language bindings.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct PredicateSpec {
    /// Predicate kind: `"c1"`, `"continuous"`, `"measurable"`, `"nonnegative"`,
    /// `"absolutely_integrable"`, `"custom"`, or `"comparison"`.
    pub kind: String,
    /// Function or custom predicate name.
    #[serde(default)]
    pub name: Option<String>,
    /// Arguments for `"custom"` predicates.
    #[serde(default)]
    pub args: Vec<String>,
    /// Left-hand symbol or rational constant for `"comparison"` predicates.
    #[serde(default)]
    pub lhs: Option<String>,
    /// Relation (`"=="`, `"!="`, `"<"`, `"<="`, `">"`, `">="`) for `"comparison"`.
    #[serde(default)]
    pub rel: Option<String>,
    /// Right-hand symbol or rational constant for `"comparison"` predicates.
    #[serde(default)]
    pub rhs: Option<String>,
}

/// JSON-serializable specification for registering a custom operator
/// commutativity / interchange axiom in both CERG and TPK.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct CommutativitySpec {
    /// Unique axiom name.
    pub name: String,
    /// Outer operator name.
    pub outer_op: String,
    /// Inner operator name.
    pub inner_op: String,
    /// Predicates that must hold in the [`Context`](crate::deduction::Context)
    /// before CERG may commute `outer_op(inner_op(...))`.
    #[serde(default)]
    pub required_predicates: Vec<PredicateSpec>,
}

fn parse_real_form(text: &str) -> Result<RealForm, ComputeError> {
    let trimmed = text.trim();
    if trimmed.is_empty() {
        return Err(ComputeError::Domain(
            "empty operand in comparison predicate".to_owned(),
        ));
    }
    if let Ok(int_val) = trimmed.parse::<i64>() {
        return Ok(RealForm::constant(Rational::from_integer(int_val.into())));
    }
    if let Some((num, den)) = trimmed.split_once('/')
        && let (Ok(n), Ok(d)) = (num.trim().parse::<i64>(), den.trim().parse::<i64>())
        && d != 0
    {
        return Ok(RealForm::constant(Rational::new(n.into(), d.into())));
    }
    Ok(RealForm::symbol(trimmed))
}

fn parse_relation(rel: &str) -> Result<Relation, ComputeError> {
    match rel.trim() {
        | "==" | "eq" => Ok(Relation::Eq),
        | "!=" | "ne" => Ok(Relation::Ne),
        | "<" | "lt" => Ok(Relation::Lt),
        | "<=" | "le" => Ok(Relation::Le),
        | ">" | "gt" => Ok(Relation::Gt),
        | ">=" | "ge" => Ok(Relation::Ge),
        | other => Err(ComputeError::Domain(format!("unknown relation `{other}`"))),
    }
}

impl PredicateSpec {
    /// Converts this declarative specification into a [`Predicate`].
    ///
    /// # Errors
    /// Returns [`ComputeError::Parse`] if required fields or relation syntax are invalid.
    pub fn to_predicate(&self) -> Result<Predicate, ComputeError> {
        let kind = self.kind.trim().to_ascii_lowercase();
        match kind.as_str() {
            | "c1" => {
                let name = self
                    .name
                    .as_deref()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| ComputeError::Domain("`c1` predicate requires `name`".into()))?;
                Ok(Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::from(
                    name.trim(),
                ))))
            },
            | "continuous" => {
                let name = self
                    .name
                    .as_deref()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| {
                        ComputeError::Domain("`continuous` predicate requires `name`".into())
                    })?;
                Ok(Predicate::Analytic(AnalyticPredicate::ContinuousBinary(
                    Arc::from(name.trim()),
                )))
            },
            | "measurable" => {
                let name = self
                    .name
                    .as_deref()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| {
                        ComputeError::Domain("`measurable` predicate requires `name`".into())
                    })?;
                Ok(Predicate::Analytic(AnalyticPredicate::MeasurableBinary(
                    Arc::from(name.trim()),
                )))
            },
            | "nonnegative" => {
                let name = self
                    .name
                    .as_deref()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| {
                        ComputeError::Domain("`nonnegative` predicate requires `name`".into())
                    })?;
                Ok(Predicate::Analytic(AnalyticPredicate::NonnegativeBinary(
                    Arc::from(name.trim()),
                )))
            },
            | "absolutely_integrable" => {
                let name = self
                    .name
                    .as_deref()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| {
                        ComputeError::Domain(
                            "`absolutely_integrable` predicate requires `name`".into(),
                        )
                    })?;
                Ok(Predicate::Analytic(
                    AnalyticPredicate::AbsolutelyIntegrableBinary(Arc::from(name.trim())),
                ))
            },
            | "custom" => {
                let name = self
                    .name
                    .as_deref()
                    .filter(|s| !s.trim().is_empty())
                    .ok_or_else(|| {
                        ComputeError::Domain("`custom` predicate requires `name`".into())
                    })?;
                Ok(Predicate::Custom {
                    name: Arc::from(name.trim()),
                    args: self.args.iter().map(|a| Arc::from(a.trim())).collect(),
                })
            },
            | "comparison" => {
                let lhs = self.lhs.as_deref().ok_or_else(|| {
                    ComputeError::Domain("`comparison` predicate requires `lhs`".into())
                })?;
                let rel = self.rel.as_deref().ok_or_else(|| {
                    ComputeError::Domain("`comparison` predicate requires `rel`".into())
                })?;
                let rhs = self.rhs.as_deref().ok_or_else(|| {
                    ComputeError::Domain("`comparison` predicate requires `rhs`".into())
                })?;
                let lhs_form = parse_real_form(lhs)?;
                let rhs_form = parse_real_form(rhs)?;
                let relation = parse_relation(rel)?;
                Ok(Predicate::Comparison(Comparison::new(
                    lhs_form, relation, &rhs_form,
                )))
            },
            | other => {
                Err(ComputeError::Domain(format!(
                    "unknown predicate kind `{other}`"
                )))
            },
        }
    }
}

impl CommutativitySpec {
    /// Converts this specification into a [`CustomCommutativityAxiom`].
    ///
    /// # Errors
    /// Returns [`ComputeError::Parse`] if any field or required predicate is invalid.
    pub fn to_axiom(&self) -> Result<CustomCommutativityAxiom, ComputeError> {
        if self.name.trim().is_empty()
            || self.outer_op.trim().is_empty()
            || self.inner_op.trim().is_empty()
        {
            return Err(ComputeError::Domain(
                "commutativity axiom requires non-empty `name`, `outer_op`, and `inner_op`".into(),
            ));
        }
        let mut required = Vec::with_capacity(self.required_predicates.len());
        for spec in &self.required_predicates {
            required.push(spec.to_predicate()?);
        }
        Ok(CustomCommutativityAxiom {
            name: Arc::from(self.name.trim()),
            outer_op: Arc::from(self.outer_op.trim()),
            inner_op: Arc::from(self.inner_op.trim()),
            required_predicates: required,
        })
    }
}

struct CustomCommutativityKernel {
    axiom_name: Arc<str>,
    outer_op: OpId,
    inner_op: OpId,
}

impl CertifiedKernel for CustomCommutativityKernel {
    fn name(&self) -> &'static str {
        "custom/commutativity"
    }

    fn certify(
        &self,
        graph: &mut Graph,
        node: NodeId,
        _env: &Env,
    ) -> Option<CertifiedDelta> {
        if graph.op(node) != self.outer_op {
            return None;
        }
        let outer_children: Vec<NodeId> = graph.children(node).to_vec();
        let inner_node = *outer_children.first()?;
        if graph.op(inner_node) != self.inner_op {
            return None;
        }
        let inner_children: Vec<NodeId> = graph.children(inner_node).to_vec();
        let first_inner = *inner_children.first()?;
        let ctx = graph.deduction_context()?;
        let cert = OperatorCommutativityCertificate::check_custom(ctx, &self.axiom_name).ok()?;

        let mut new_outer_args = Vec::with_capacity(outer_children.len());
        new_outer_args.push(first_inner);
        if let Some(rest) = outer_children.get(1..) {
            new_outer_args.extend_from_slice(rest);
        }
        let swapped_inner = graph.node(self.outer_op, &new_outer_args);

        let mut new_inner_args = Vec::with_capacity(inner_children.len());
        new_inner_args.push(swapped_inner);
        if let Some(rest) = inner_children.get(1..) {
            new_inner_args.extend_from_slice(rest);
        }
        let target = graph.node(self.inner_op, &new_inner_args);
        let judgment = Judgment::from_operator_commutativity(cert, ProofSupport::default());
        Some(CertifiedDelta::Proven {
            judgment,
            target: Some(target),
        })
    }
}

fn parse_op_flags(flags: &[String]) -> Result<OpFlags, ComputeError> {
    let mut out = OpFlags::NONE;
    for flag in flags {
        match flag.trim().to_ascii_lowercase().as_str() {
            | "commutative" => out = out.with(OpFlags::COMMUTATIVE),
            | "associative" => out = out.with(OpFlags::ASSOCIATIVE),
            | "heavy" => out = out.with(OpFlags::HEAVY),
            | "leaf" => out = out.with(OpFlags::LEAF),
            | "transparent" => out = out.with(OpFlags::TRANSPARENT),
            | "predicate" => out = out.with(OpFlags::PREDICATE),
            | "opaque_on_apply" => out = out.with(OpFlags::OPAQUE_ON_APPLY),
            | other => {
                return Err(ComputeError::Domain(format!(
                    "unknown operator flag `{other}`"
                )));
            },
        }
    }
    Ok(out)
}

impl Session {
    /// Registers a new open operator (with optional [`EvalDyn`] evaluator, flags,
    /// default [`Facts`], and normalization rewrites) into the session's compute graph.
    ///
    /// # Errors
    /// Returns [`ComputeError::Parse`] if `spec` is invalid or [`ComputeError::Rule`] if
    /// plugin installation fails.
    pub fn register_operator_spec(
        &self,
        spec: &OperatorSpec,
        eval_dyn: Option<Arc<dyn EvalDyn>>,
    ) -> Result<OpId, ComputeError> {
        let name = spec.name.trim().to_owned();
        if name.is_empty() {
            return Err(ComputeError::Domain("operator name cannot be empty".into()));
        }
        let arity =
            match spec.arity {
                | Some(n) => {
                    Arity::Fixed(u8::try_from(n).map_err(|_| {
                        ComputeError::Domain("operator arity exceeds u8::MAX".into())
                    })?)
                },
                | None => Arity::Variadic,
            };
        let flags = parse_op_flags(&spec.flags)?;
        let on_reals = Facts::from_bits(spec.on_reals_facts);
        let always = Facts::from_bits(spec.always_facts);
        let doc = spec.doc.clone();
        let rewrites = spec.rewrites.clone();
        let plugin_name = format!("ext/op/{name}/{}", next_ext_id());

        let registered_op = Arc::new(std::sync::Mutex::new(None));
        let registered_op_out = Arc::clone(&registered_op);

        let plugin = SimplePlugin::new(&plugin_name, "0.1.0", move |reg| {
            let mut desc = OpDescriptor::new(&name, arity).flags(flags);
            if let Some(ref text) = doc {
                desc = desc.doc(text);
            }
            if let Some(ref eval) = eval_dyn {
                desc = desc.eval_dyn(Arc::clone(eval));
                desc = desc.dynamic_reason(DynamicReason::Request);
            } else {
                let sig = match arity {
                    | Arity::Fixed(n) => Signature::scalars(usize::from(n), TypeExpr::Real),
                    | Arity::Variadic => Signature::scalars(1, TypeExpr::Real),
                };
                desc = desc.signature(sig).dynamic_reason(DynamicReason::Request);
            }
            let op = reg.register_op(desc)?;
            reg.register_facts(op, on_reals, always);
            if !rewrites.is_empty() {
                let refs: Vec<&str> = rewrites.iter().map(String::as_str).collect();
                reg.register_rewrites(Tier::Normalize, &refs)?;
            }
            if let Ok(mut guard) = registered_op_out.lock() {
                *guard = Some(op);
            }
            Ok(())
        });

        self.register_shared(Box::new(plugin))
            .map_err(|err| ComputeError::Domain(err.to_string()))?;
        registered_op
            .lock()
            .ok()
            .and_then(|g| *g)
            .ok_or_else(|| ComputeError::Domain("operator registration did not record OpId".into()))
    }

    /// Registers textual rewrite rules in the requested [`Tier`] for this session.
    ///
    /// # Errors
    /// Returns [`ComputeError::Rule`] if parsing or installation fails.
    pub fn register_rewrites_in_tier(
        &self,
        tier: Tier,
        rules: &[&str],
    ) -> Result<(), ComputeError> {
        let owned: Vec<String> = rules.iter().map(|s| (*s).to_owned()).collect();
        let plugin_name = format!("ext/rewrites/{}", next_ext_id());
        let plugin = SimplePlugin::new(&plugin_name, "0.1.0", move |reg| {
            let refs: Vec<&str> = owned.iter().map(String::as_str).collect();
            reg.register_rewrites(tier, &refs)?;
            Ok(())
        });
        self.register_shared(Box::new(plugin))
            .map(|_| ())
            .map_err(|err| ComputeError::Domain(err.to_string()))
    }

    /// Installs a TPK-certified [`CustomCommutativityAxiom`] into the session's CERG
    /// via [`CertifiedKernelBridge`](crate::graph::CertifiedKernelBridge).
    ///
    /// # Errors
    /// Returns [`ComputeError::Rule`] if `outer_op` or `inner_op` is not registered or
    /// plugin installation fails.
    pub fn register_commutativity_axiom(
        &self,
        axiom: CustomCommutativityAxiom,
    ) -> Result<(), ComputeError> {
        let plugin_name = format!("ext/comm/{}/{}", axiom.name, next_ext_id());
        let plugin = SimplePlugin::new(&plugin_name, "0.1.0", move |reg| {
            let outer_op = reg
                .graph()
                .ops()
                .iter()
                .find(|(_, d)| d.name == axiom.outer_op)
                .map(|(id, _)| id)
                .ok_or_else(|| {
                    OpError::Domain(format!("unknown outer operator `{}`", axiom.outer_op))
                })?;
            let inner_op = reg
                .graph()
                .ops()
                .iter()
                .find(|(_, d)| d.name == axiom.inner_op)
                .map(|(id, _)| id)
                .ok_or_else(|| {
                    OpError::Domain(format!("unknown inner operator `{}`", axiom.inner_op))
                })?;
            reg.register_certified_kernel(
                Tier::Normalize,
                vec![outer_op],
                CustomCommutativityKernel {
                    axiom_name: Arc::clone(&axiom.name),
                    outer_op,
                    inner_op,
                },
            );
            Ok(())
        });
        self.register_shared(Box::new(plugin))
            .map(|_| ())
            .map_err(|err| ComputeError::Domain(err.to_string()))
    }
}
