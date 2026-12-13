//! Proof composition for facts produced by an earlier symbolic operation.

use std::collections::BTreeSet;
use std::sync::Arc;

use super::Certificate;
use super::Context;
use super::Predicate;
use super::PremiseOrigin;
use super::Proof;
use super::ProofSupport;

const RETAINED_LEMMAS: usize = 12;
const MAX_COMPOSITION_DEPTH: usize = 3;

/// A proved proposition together with its original, independently replayable
/// derivation. Importing it into a different context requires another replay.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct CheckedLemma {
    goal: Predicate,
    proof: Certificate,
}

impl CheckedLemma {
    /// The conclusion of this derivation.
    #[must_use]
    pub const fn goal(&self) -> &Predicate {
        &self.goal
    }

    /// Replay and recover the original premises in the receiving context.
    #[must_use]
    pub fn replay(
        &self,
        context: &Context,
    ) -> Option<ProofSupport> {
        context.check_predicate_with_support(&self.goal, &self.proof)
    }

    fn checked(
        context: &Context,
        goal: Predicate,
        proof: Certificate,
    ) -> Option<Self> {
        let lemma = Self { goal, proof };
        (lemma.depth() <= MAX_COMPOSITION_DEPTH).then_some(())?;
        lemma.replay(context)?;
        Some(lemma)
    }

    fn depth(&self) -> usize {
        match &self.proof.0 {
            | Proof::UsingLemmas { lemmas, .. } => {
                1_usize.saturating_add(lemmas.iter().map(|lemma| lemma.depth()).max().unwrap_or(0))
            },
            | _ => 0,
        }
    }
}

type ScopedLemma<'a> = (PremiseOrigin, &'a CheckedLemma, ProofSupport);

impl Context {
    /// Check a supplied certificate and package it for later proof queries.
    #[must_use]
    pub fn checked_lemma(
        &self,
        goal: Predicate,
        proof: Certificate,
    ) -> Option<CheckedLemma> {
        CheckedLemma::checked(self, goal, proof)
    }

    /// Retain a theorem if its certificate replays in this context. This
    /// does not add a premise or confer authority on the original producer.
    pub fn retain_lemma(
        &mut self,
        lemma: CheckedLemma,
    ) -> bool {
        if self.learned.iter().any(|known| known.goal == lemma.goal) {
            return self.recalled(&lemma.goal).is_some();
        }
        if lemma.replay(self).is_none() {
            return false;
        }
        if self.learned.len() >= RETAINED_LEMMAS {
            self.learned.rotate_left(1);
            self.learned.pop();
        }
        self.decision_cache.clear();
        self.learned.push(Arc::new(lemma));
        true
    }

    pub(super) fn recalled(
        &self,
        goal: &Predicate,
    ) -> Option<Certificate> {
        let lemma = self
            .learned
            .iter()
            .rev()
            .find(|lemma| &lemma.goal == goal)?;
        lemma.replay(self)?;
        Some(lemma.proof.clone())
    }

    pub(super) fn by_lemmas(
        &self,
        goal: &Predicate,
    ) -> Option<Certificate> {
        let lemmas = self
            .learned
            .iter()
            .filter(|lemma| lemma.depth() < MAX_COMPOSITION_DEPTH)
            .cloned()
            .collect::<Vec<_>>();
        let (extended, _) = self.lemma_scope(&lemmas)?;
        let proof = match goal {
            | Predicate::Comparison(comparison) => extended.search_comparison(comparison)?,
            | _ => extended.search_proposition(goal)?,
        };
        let certificate = Certificate(Proof::UsingLemmas {
            lemmas,
            proof: Box::new(proof),
        });
        self.check_predicate(goal, &certificate)
            .then_some(certificate)
    }

    pub(super) fn check_lemmas(
        &self,
        goal: &Predicate,
        lemmas: &[Arc<CheckedLemma>],
        proof: &Certificate,
    ) -> Option<ProofSupport> {
        let (extended, replayed) = self.lemma_scope(lemmas)?;
        let mut support = extended.check_predicate_with_support(goal, proof)?;
        for (origin, lemma, premises) in replayed {
            if support.uses().iter().any(|used| used.origin() == origin) {
                support.discharge(origin, lemma.goal());
                support.extend(premises);
            }
        }
        Some(support)
    }

    fn lemma_scope<'a>(
        &self,
        lemmas: &'a [Arc<CheckedLemma>],
    ) -> Option<(Self, Vec<ScopedLemma<'a>>)> {
        if lemmas.is_empty() || lemmas.len() > RETAINED_LEMMAS {
            return None;
        }
        let mut occupied = self
            .tagged
            .iter()
            .map(|tag| tag.source.origin())
            .chain(self.real_declarations.values().copied())
            .chain(self.scalar_domains.values().copied())
            .filter_map(|origin| {
                match origin {
                    | PremiseOrigin::Local(id) => Some(id),
                    | _ => None,
                }
            })
            .collect::<BTreeSet<_>>();
        let mut temporary = self.clone();
        temporary.learned.clear();
        let mut support = Vec::with_capacity(lemmas.len());
        for lemma in lemmas {
            if lemma.depth() >= MAX_COMPOSITION_DEPTH {
                return None;
            }
            // Replay every lemma against the parent. Other temporary
            // hypotheses cannot be used to justify it.
            let premises = lemma.replay(self)?;
            let id = (0..=u64::try_from(occupied.len()).ok()?).find(|&id| occupied.insert(id))?;
            let origin = PremiseOrigin::Local(id);
            temporary = temporary.assuming_predicate_from(lemma.goal.clone(), origin);
            support.push((origin, lemma.as_ref(), premises));
        }
        Some((temporary, support))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Comparison;
    use crate::deduction::RealForm;
    use crate::deduction::Relation;

    #[test]
    fn cut_replay_replaces_temporary_support_with_the_original_source() {
        let subject = RealForm::symbol("x");
        let zero = RealForm::default();
        let premise = Comparison::new(subject.clone(), Relation::Gt, &zero);
        let goal = Predicate::from(Comparison::new(subject, Relation::Ne, &zero));
        let mut context = Context::default().assuming_from(premise, PremiseOrigin::Lexical(3));
        let proof = context.prove_predicate(&goal).unwrap();
        let lemma = context.checked_lemma(goal.clone(), proof).unwrap();
        assert!(context.retain_lemma(lemma));
        let proof = context.by_lemmas(&goal).unwrap();
        let support = context.check_predicate_with_support(&goal, &proof).unwrap();
        assert_eq!(support.uses().len(), 1);
        assert_eq!(support.uses()[0].origin(), PremiseOrigin::Lexical(3));
        assert!(!Context::default().check_predicate(&goal, &proof));
        context.remove_point_facts(Some(&BTreeSet::from([Arc::from("y")])));
        assert!(context.recalled(&goal).is_some());
        context.remove_point_facts(Some(&BTreeSet::from([Arc::from("x")])));
        assert!(context.recalled(&goal).is_none());
    }
}
