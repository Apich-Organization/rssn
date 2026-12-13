//! Statement-bound replay of tactic proposals. A valid certificate for
//! an unrelated theorem never authorises a concrete e-class merge.

use super::EqualitySupport;
use super::Graph;
use super::NodeId;
use super::op::core;
use crate::deduction::AnalyticPredicate;
use crate::deduction::Comparison;
use crate::deduction::Context;
use crate::deduction::Decision;
use crate::deduction::Judgment;
use crate::deduction::JudgmentClaim;
use crate::deduction::OperatorCommutativityCertificate as Swap;
use crate::deduction::Predicate;
use crate::deduction::ProofSupport;
use crate::deduction::ProofTerm;
use crate::deduction::Relation;
use crate::kernels::par;
use std::sync::Arc;

/// Installed only by the built-in calculus rule set. Operator spelling
/// alone cannot identify the implementation of a theorem.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum CalculusRole {
    Derivative,
    Integral,
    Limit,
    Infinity,
}

pub fn checked_requirements(
    context: &Context,
    requirements: &[Predicate],
) -> Option<ProofSupport> {
    let checked = par::map_slice(requirements, 4, |p| {
        let Decision::Proven(proof) = context.decide_predicate(p) else {
            return None;
        };
        context.check_predicate_with_support(p, &proof)
    });
    let mut support = ProofSupport::default();
    for item in checked {
        support.extend(item?);
    }
    Some(support)
}

impl Graph {
    pub(super) fn check_delta(
        &self,
        source: NodeId,
        target: NodeId,
        judgment: &Judgment,
    ) -> Option<EqualitySupport> {
        if source.index() >= self.len() || target.index() >= self.len() {
            return None;
        }
        let empty = Context::default();
        let context = self.deduction_context().unwrap_or(&empty);
        let mut support = match (&judgment.claim, &judgment.proof) {
            | (JudgmentClaim::Scalar(Predicate::Comparison(claim)), ProofTerm::Scalar(proof)) => {
                let mut names = std::collections::BTreeSet::<Arc<str>>::new();
                let mut lower = |node| {
                    self.exact_real_form(node, |name| {
                        names.insert(Arc::from(name));
                        context.declares_real(name)
                    })
                };
                let lhs = lower(source)?;
                let rhs = lower(target)?;
                if claim != &Comparison::new(lhs.clone(), Relation::Eq, &rhs)
                    && claim != &Comparison::new(rhs, Relation::Eq, &lhs)
                {
                    return None;
                }
                let mut support = EqualitySupport::from(context.check_with_support(claim, proof)?);
                support.real_inputs.extend(names);
                support
            },
            | (
                JudgmentClaim::OperatorCommutativity(description),
                ProofTerm::OperatorCommutativity(cert),
            ) if description == &cert.description() => {
                cert.check(context).ok()?;
                self.check_swap(source, target, cert, context)?
            },
            | _ => return None,
        };
        // Caller-supplied dependencies may strengthen, never replace, the
        // dependencies independently recovered from the current scope.
        support.extend(judgment.support.clone().into());
        Some(support)
    }

    fn check_swap(
        &self,
        source: NodeId,
        target: NodeId,
        cert: &Swap,
        context: &Context,
    ) -> Option<EqualitySupport> {
        let (&inner, outer_args) = self.children(source).split_first()?;
        let (&body, inner_args) = self.children(inner).split_first()?;
        let (&new_outer, new_inner_args) = self.children(target).split_first()?;
        let (&new_body, new_outer_args) = self.children(new_outer).split_first()?;
        if self.op(source) != self.op(new_outer)
            || self.op(inner) != self.op(target)
            || self.payload(source) != self.payload(new_outer)
            || self.payload(inner) != self.payload(target)
            || outer_args != new_outer_args
            || inner_args != new_inner_args
            || body != new_body
        {
            return None;
        }
        let name = |node| self.ops().get(self.op(node)).name.as_ref();
        let role = |node| self.ops().attr::<CalculusRole>(self.op(node)).copied();
        let symbol = |node| self.as_symbol(node).map(|s| self.interner().symbol_name(s));
        let pair = |f: &str, a: NodeId, b: NodeId| {
            self.op(body) == core::APPLY
                && matches!(self.children(body), &[head,x,y]
                if symbol(head) == Some(f) && ![a, b].contains(&head) && (x,y) == (a,b))
        };
        let mut support = EqualitySupport::default();
        let requirements = match cert {
            | Swap::Custom {
                outer_op,
                inner_op,
                satisfied_premises,
                ..
            } if name(source) == outer_op.as_ref() && name(inner) == inner_op.as_ref() => {
                satisfied_premises.clone()
            },
            | Swap::Schwarz(c)
                if role(source) == Some(CalculusRole::Derivative)
                    && self.op(source) == self.op(inner) =>
            {
                let (&[a], &[b]) = (outer_args, inner_args) else {
                    return None;
                };
                if symbol(a)? != c.var_a.as_ref()
                    || symbol(b)? != c.var_b.as_ref()
                    || !(pair(&c.function, a, b) || pair(&c.function, b, a))
                {
                    return None;
                }
                vec![Predicate::Custom {
                    name: Arc::from("C2Binary"),
                    args: vec![Arc::clone(&c.function)],
                }]
            },
            | Swap::MonotoneConvergence(_) | Swap::DominatedConvergence(_)
                if role(source) == Some(CalculusRole::Limit)
                    && role(inner) == Some(CalculusRole::Integral) =>
            {
                let (&[t, at], &[x, lo, hi]) = (outer_args, inner_args) else {
                    return None;
                };
                if symbol(t)? == symbol(x)?
                    || role(at) != Some(CalculusRole::Infinity)
                    || !self.children(at).is_empty()
                {
                    return None;
                }
                for endpoint in [lo, hi] {
                    self.exact_real_form(endpoint, |s| {
                        support.real_inputs.insert(Arc::from(s));
                        context.declares_real(s) && symbol(t) != Some(s) && symbol(x) != Some(s)
                    })?;
                }
                let (f, measure, condition, extra) = match cert {
                    | Swap::MonotoneConvergence(c) => {
                        (
                            &c.sequence_fn,
                            &c.measure_name,
                            Predicate::Custom {
                                name: Arc::from("MonotoneIntegrableLimitFirst"),
                                args: vec![Arc::clone(&c.sequence_fn), Arc::clone(&c.measure_name)],
                            },
                            Some(AnalyticPredicate::NonnegativeBinary(Arc::clone(
                                &c.sequence_fn,
                            ))),
                        )
                    },
                    | Swap::DominatedConvergence(c) => {
                        (
                            &c.sequence_fn,
                            &c.measure_name,
                            Predicate::Custom {
                                name: Arc::from("DominatedLimitFirst"),
                                args: vec![
                                    Arc::clone(&c.sequence_fn),
                                    Arc::clone(&c.dominator_fn),
                                    Arc::clone(&c.measure_name),
                                ],
                            },
                            None,
                        )
                    },
                    | _ => return None,
                };
                if measure.as_ref() != "lebesgue" || !pair(f, t, x) {
                    return None;
                }
                let mut facts = vec![
                    Predicate::Analytic(AnalyticPredicate::MeasurableBinary(Arc::clone(f))),
                    condition,
                ];
                facts.extend(extra.map(Predicate::Analytic));
                facts
            },
            | _ => return None,
        };
        support.extend(checked_requirements(context, &requirements)?.into());
        Some(support)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::CustomCommutativityAxiom;
    use crate::deduction::PremiseOrigin;
    use crate::deduction::RealForm;
    use crate::graph::Arity;
    use crate::graph::OpDescriptor;

    #[test]
    fn scalar_delta_is_bound_to_the_actual_pair_and_lexical_source() {
        let mut graph = Graph::new();
        let [a, b, c] = ["a", "b", "c"].map(|s| graph.sym(s));
        let eq = Comparison::new(RealForm::symbol("a"), Relation::Eq, &RealForm::symbol("b"));
        let ctx = Context::default()
            .assuming_from(eq.clone(), PremiseOrigin::Lexical(12))
            .with_real("c");
        let proof = ctx.prove(&eq).unwrap();
        let judgment = Judgment::from_scalar(eq.into(), proof, ProofSupport::default());
        assert!(graph.check_delta(a, b, &judgment).is_none());
        graph.set_deduction_context(Arc::new(ctx));
        assert!(graph.check_delta(a, c, &judgment).is_none());
        assert!(graph.check_delta(a, NodeId::NONE, &judgment).is_none());
        let support = graph.check_delta(a, b, &judgment).unwrap();
        assert_eq!(
            support.premises.uses().first().unwrap().origin(),
            PremiseOrigin::Lexical(12)
        );
        assert_eq!(support.real_inputs.len(), 2);
        graph.begin_proof_trace();
        graph.propose_judgment(a, b, judgment.id, support.clone());
        assert!(!graph.same(a, b));
        assert!(graph.commit_proposed_equality(a, b));
        assert_eq!(graph.certified_proof_support(a, b), Some(support));
    }

    #[test]
    fn outer_and_inner_trailing_arguments_must_survive_a_swap() {
        let mut graph = Graph::new();
        for name in ["f", "g"] {
            graph
                .ops_mut()
                .register(OpDescriptor::new(name, Arity::Fixed(2)))
                .unwrap();
        }
        let src = graph.parse("f(g(x,y),z)").unwrap();
        let good = graph.parse("g(f(x,z),y)").unwrap();
        let altered = graph.parse("g(f(x,y),z)").unwrap();
        let axiom = CustomCommutativityAxiom {
            name: Arc::from("fg"),
            outer_op: Arc::from("f"),
            inner_op: Arc::from("g"),
            required_predicates: vec![],
        };
        let ctx = Context::default().with_commutativity_axiom(axiom);
        let cert = Swap::check_custom(&ctx, "fg").unwrap();
        graph.set_deduction_context(Arc::new(ctx));
        let judgment = Judgment::from_operator_commutativity(cert, ProofSupport::default());
        assert!(graph.check_delta(src, good, &judgment).is_some());
        assert!(graph.check_delta(src, altered, &judgment).is_none());
    }
}
