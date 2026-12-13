//! Formal labeled joint integrals in their two checked conditional orders.

use std::collections::BTreeSet;

use crate::deduction::BoxAxis;
use crate::deduction::BoxEndpoint;
use crate::deduction::Context;
use crate::deduction::DisintegratedIntegralCertificate;
use crate::deduction::DisintegratedIntegralClaim;
use crate::deduction::DisintegratedIntegralDecision;
use crate::deduction::DisintegratedIntegralUnknown;
use crate::deduction::DisintegrationUnknown;
use crate::deduction::FiniteJointMeasure;
use crate::deduction::LabeledMeasure;
use crate::deduction::RealForm;
use crate::graph::Arity;
use crate::graph::DimRule;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::OpDescriptor;
use crate::graph::OpId;
use crate::graph::RuleError;
use crate::graph::rule::Installer;
use crate::kernel::infer::term;
use crate::kernel::signature::Signature;
use crate::kernel::signature::TypeExpr;
use crate::kernel::signature::Variadic;

use super::general_measure::lower_fiber_measure;
use super::general_measure::node_rational;
use super::interchange::lower_analytic;

const MAX_FIBERS: u8 = 64;
const MAX_NODES: usize = 512;
const MAX_DEPTH: usize = 64;

#[derive(Clone, Copy, Eq, PartialEq)]
enum Syntax {
    Law,
    Fiber,
    Labels,
    Observations,
    GivenLabel,
    Posterior,
}

#[derive(Clone, Copy)]
pub(super) struct JointSwap {
    labels: OpId,
    observations: OpId,
    given_label: OpId,
    posterior: OpId,
}

pub(super) fn install(i: &mut Installer<'_>) -> Result<JointSwap, RuleError> {
    let mut tag = |name, arity, syntax, binder: Option<u32>, dim, doc| {
        let signature = match syntax {
            | Syntax::Law => {
                Signature::new(vec![TypeExpr::Real, TypeExpr::Real], term()).variadic(Variadic {
                    min: 1,
                    max: Some(MAX_FIBERS),
                    elem: term(),
                })
            },
            | Syntax::Fiber => {
                Signature::new(vec![TypeExpr::Real, TypeExpr::Symbol, term()], term())
            },
            | Syntax::Labels | Syntax::Observations => {
                Signature::new(vec![term(), TypeExpr::Symbol, term()], term())
            },
            | Syntax::GivenLabel | Syntax::Posterior => {
                Signature::new(vec![term(), TypeExpr::Symbol], term())
            },
        };
        let mut descriptor = OpDescriptor::new(name, arity)
            .doc(doc)
            .signature(signature.with_dim(dim));
        if let Some(scope) = binder {
            descriptor = descriptor.binder(1, scope);
        }
        let op = i.op(descriptor)?;
        i.graph().ops_mut().set_attr(op, syntax);
        i.dim(op, dim);
        Ok::<OpId, RuleError>(op)
    };
    tag(
        "finite_joint_measure",
        Arity::Variadic,
        Syntax::Law,
        None,
        DimRule::NonMetric,
        "An exact bounded observation interval and 1 to 64 labeled measure fibers.",
    )?;
    tag(
        "measure_fiber",
        Arity::Fixed(3),
        Syntax::Fiber,
        Some(0b100),
        DimRule::NonMetric,
        "A label and an observation binder for its scalar measure descriptor.",
    )?;
    let dim = || DimRule::SumOver { f: 0, index: 1 };
    let labels = tag(
        "joint_label_integral",
        Arity::Fixed(3),
        Syntax::Labels,
        Some(1),
        dim(),
        "Integrate the conditional observation integral against the label marginal.",
    )?;
    let observations = tag(
        "joint_observation_integral",
        Arity::Fixed(3),
        Syntax::Observations,
        Some(1),
        dim(),
        "Integrate the posterior label integral against the observation marginal.",
    )?;
    let given_label = tag(
        "joint_observation_given_label",
        Arity::Fixed(2),
        Syntax::GivenLabel,
        Some(1),
        dim(),
        "Inner observation integral under the enclosing label's conditional measure.",
    )?;
    let posterior = tag(
        "joint_label_posterior",
        Arity::Fixed(2),
        Syntax::Posterior,
        Some(1),
        dim(),
        "Inner label integral under the enclosing observation's posterior measure.",
    )?;
    Ok(JointSwap {
        labels,
        observations,
        given_label,
        posterior,
    })
}

fn syntax(
    graph: &Graph,
    node: NodeId,
) -> Option<Syntax> {
    graph.ops().attr(graph.op(node)).copied()
}

struct Plan {
    body: NodeId,
    label: NodeId,
    observation: NodeId,
    law: NodeId,
    labels_first: bool,
    claim: DisintegratedIntegralClaim,
}

fn request(
    graph: &Graph,
    root: NodeId,
) -> Option<Plan> {
    let (labels_first, expected) = match syntax(graph, root)? {
        | Syntax::Labels => (true, Syntax::GivenLabel),
        | Syntax::Observations => (false, Syntax::Posterior),
        | _ => return None,
    };
    let &[inner, outside, law] = graph.children(root) else {
        return None;
    };
    if syntax(graph, inner)? != expected || syntax(graph, law)? != Syntax::Law {
        return None;
    }
    let &[body, inside] = graph.children(inner) else {
        return None;
    };
    if graph.as_symbol(outside)? == graph.as_symbol(inside)? {
        return None;
    }
    let (label, observation) = if labels_first {
        (outside, inside)
    } else {
        (inside, outside)
    };
    let &[lower, upper, ref entries @ ..] = graph.children(law) else {
        return None;
    };
    if !(1..=usize::from(MAX_FIBERS)).contains(&entries.len()) {
        return None;
    }
    let endpoint = |node| {
        Some(BoxEndpoint::Closed(RealForm::constant(node_rational(
            graph, node,
        )?)))
    };
    let axis = BoxAxis {
        lower: Some(endpoint(lower)?),
        upper: Some(endpoint(upper)?),
    };
    let mut fuel = MAX_NODES;
    let fibers = entries
        .iter()
        .map(|&entry| {
            fuel = fuel.checked_sub(1)?;
            if syntax(graph, entry)? != Syntax::Fiber {
                return None;
            }
            let &[label, coordinate, measure] = graph.children(entry) else {
                return None;
            };
            graph.as_symbol(coordinate)?;
            Some(LabeledMeasure {
                label: node_rational(graph, label)?,
                measure: lower_fiber_measure(graph, measure, coordinate, &mut fuel)?,
            })
        })
        .collect::<Option<_>>()?;
    let integrand = lower_analytic(graph, body, &[label, observation], &mut fuel, MAX_DEPTH)?;
    let claim = DisintegratedIntegralClaim {
        measure: FiniteJointMeasure {
            observation: axis,
            fibers,
        },
        integrand,
        outer_symbols: BTreeSet::new(),
    };
    Some(Plan {
        body,
        label,
        observation,
        law,
        labels_first,
        claim,
    })
}

pub fn explain(
    graph: &Graph,
    root: NodeId,
    context: &Context,
) -> DisintegratedIntegralDecision {
    let Some(plan) = request(graph, root) else {
        return DisintegratedIntegralDecision::Unknown(
            DisintegratedIntegralUnknown::Disintegration(DisintegrationUnknown::UnsupportedDomain),
        );
    };
    context.decide_disintegrated_integral(plan.claim)
}

pub fn check(
    graph: &Graph,
    root: NodeId,
    context: &Context,
    proof: &DisintegratedIntegralCertificate,
) -> bool {
    request(graph, root)
        .is_some_and(|plan| context.check_disintegrated_integral(&plan.claim, proof))
}

impl JointSwap {
    pub(super) fn accepts(
        graph: &Graph,
        node: NodeId,
    ) -> bool {
        matches!(
            syntax(graph, node),
            Some(Syntax::Labels | Syntax::Observations)
        )
    }

    pub(super) fn verified(
        self,
        graph: &mut Graph,
        root: NodeId,
        source: NodeId,
    ) -> Option<NodeId> {
        let plan = request(graph, source)?;
        let empty = Context::default();
        let context = graph.deduction_context().unwrap_or(&empty);
        let DisintegratedIntegralDecision::Proven(proof) =
            context.decide_disintegrated_integral(plan.claim.clone())
        else {
            return None;
        };
        let support = if graph.traces_proofs() {
            Some(context.check_disintegrated_integral_with_support(&plan.claim, &proof)?)
        } else {
            if !context.check_disintegrated_integral(&plan.claim, &proof) {
                return None;
            }
            None
        };
        let (outer, inner, outside, inside) = if plan.labels_first {
            (
                self.observations,
                self.posterior,
                plan.observation,
                plan.label,
            )
        } else {
            (self.labels, self.given_label, plan.label, plan.observation)
        };
        let body = graph.try_node(inner, &[plan.body, inside])?;
        let answer = graph.try_node(outer, &[body, outside, plan.law])?;
        if let Some(support) = support {
            graph.propose_certified_equality(root, answer, support.into());
        }
        graph.retain_proof_source(answer);
        Some(answer)
    }
}
