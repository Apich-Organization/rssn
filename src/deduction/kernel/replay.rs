//! Replay an immutable judgment DAG without expanding shared subtrees.
//! Combinators are obligations on the shape of the claim and on every child.
//! After checking those obligations, leaf checks are independent.

use super::Context;
use super::Judgment;
use super::JudgmentClaim;
use super::Predicate;
use super::ProofDiagnostic;
use super::ProofTerm;
use super::Relation;
use crate::kernels::par;
use std::collections::HashSet;
use std::sync::Arc;

const MAX_REFERENCES: usize = 65_536;

fn budget() -> ProofDiagnostic {
    ProofDiagnostic::new("judgment DAG replay").with_budget_exhausted(true)
}

fn mismatch() -> ProofDiagnostic {
    ProofDiagnostic::new("combinator does not justify this conclusion")
        .with_attempted("TPK::verify")
}

impl Judgment {
    /// Check a graph-independent proof. Closed higher-order statements are
    /// checked in the empty theory. For integration leaves use
    /// [`crate::Session::verify_judgment`] with the original configuration.
    ///
    /// # Errors
    /// Rejects inconsistent certificates, missing dependencies and exhaustion.
    pub fn verify(
        &self,
        context: &Context,
    ) -> Result<(), ProofDiagnostic> {
        self.verify_with_graph(context, |_| {
            Err(
                ProofDiagnostic::new("integration replay needs the original session")
                    .with_attempted("Session::verify_judgment"),
            )
        })
    }

    pub(crate) fn verify_with_graph(
        &self,
        context: &Context,
        mut graph_leaf: impl FnMut(&Self) -> Result<(), ProofDiagnostic>,
    ) -> Result<(), ProofDiagnostic> {
        // IDs are transport metadata. Two different judgments with the
        // same ID must still both be checked. All references remain live.
        let mut seen = HashSet::new();
        let mut pending = vec![self];
        let mut leaves = Vec::new();
        let mut graph = Vec::new();
        let mut fuel = MAX_REFERENCES;
        while let Some(node) = pending.pop() {
            if crate::cancellation::is_cancelled() {
                return Err(budget());
            }
            if !seen.insert(std::ptr::from_ref(node)) {
                continue;
            }
            match &node.proof {
                | ProofTerm::Cut { lemma, body } => {
                    if node.claim != body.claim {
                        return Err(mismatch());
                    }
                    fuel = fuel.checked_sub(2).ok_or_else(budget)?;
                    pending.push(body.as_ref());
                    pending.push(lemma.as_ref());
                },
                | ProofTerm::Compose {
                    premises: children, ..
                }
                | ProofTerm::Congruence { children, .. } => {
                    // A free-form rule name has no logical force. Without
                    // concrete operators these are aggregate reports only.
                    if children.is_empty() || !matches!(&node.claim, JudgmentClaim::Compound(_)) {
                        return Err(mismatch());
                    }
                    fuel = fuel.checked_sub(children.len()).ok_or_else(budget)?;
                    if matches!(&node.proof, ProofTerm::Congruence { .. })
                        && !children.iter().all(|c| {
                            matches!(&c.claim,
                            JudgmentClaim::Scalar(Predicate::Comparison(eq))
                                if eq.relation == Relation::Eq)
                        })
                    {
                        return Err(mismatch());
                    }
                    pending.extend(children.iter().rev().map(Arc::as_ref));
                },
                | ProofTerm::DifferentialIdentity { .. } | ProofTerm::IntegrationObstruction(_) => {
                    graph.push(node);
                },
                | _ => leaves.push(node),
            }
        }
        // Keep the Session on its owner thread. Ordered collection makes
        // rejection independent of worker completion order.
        for batch in leaves.chunks(256) {
            for result in par::map_slice(batch, 4, |leaf| leaf.verify_leaf(context)) {
                result?;
            }
        }
        for leaf in graph {
            graph_leaf(leaf)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Comparison;
    use crate::deduction::ProofSupport;
    use crate::deduction::RealForm;

    #[test]
    fn replay_uses_object_identity_and_checks_the_cut_conclusion() {
        let ctx = Context::default().with_real("a");
        let a = RealForm::symbol("a");
        let eq = Comparison::new(a.clone(), Relation::Eq, &a);
        let valid = Arc::new(Judgment::from_scalar(
            eq.clone().into(),
            ctx.prove(&eq).unwrap(),
            ProofSupport::default(),
        ));
        let mut bad = (*valid).clone();
        bad.claim = JudgmentClaim::Scalar(Comparison::new(a.clone(), Relation::Ne, &a).into());
        let report = || JudgmentClaim::Compound("pair".into());
        let forged = Judgment::compose("pair", vec![Arc::clone(&valid), Arc::new(bad)], report());
        assert!(forged.verify(&ctx).is_err());
        let mut bad_cut = Judgment::cut(Arc::clone(&valid), Arc::clone(&valid));
        bad_cut.claim = report();
        assert!(bad_cut.verify(&ctx).is_err());
        let mut shared = valid;
        for _ in 0..40 {
            shared = Arc::new(Judgment::compose(
                "pair",
                vec![Arc::clone(&shared), shared],
                report(),
            ));
        }
        assert!(shared.verify(&ctx).is_ok());
    }
}
