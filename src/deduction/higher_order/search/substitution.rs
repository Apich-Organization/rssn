//! Backward equality substitution over typed, capture-avoiding motives.

use std::collections::VecDeque;
use std::sync::Arc;

use super::super::syntax::Check;
use super::super::syntax::Sort;
use super::super::syntax::Term;
use super::super::terms::Work;
use super::super::terms::compare;
use super::super::terms::normalize;
use super::super::terms::open;
use super::super::verifier::Certificate;
use super::Application;
use super::Attempt;
use super::Fact;
use super::Proof;
use super::Search;
use super::attempt;

const MAX_SITES: usize = 32;
const MAX_PREDECESSORS: usize = 24;
const MAX_SUBSTITUTIONS: usize = 8;

struct Predecessor {
    formula: Term,
    motive: Term,
    equality: Proof,
}

impl Predecessor {
    fn prove(
        self,
        evidence: Proof,
    ) -> Proof {
        Arc::new(Certificate::Substitute {
            equality: self.equality,
            motive: self.motive,
            evidence,
        })
    }
}

impl Search<'_> {
    pub(super) fn substitute_goal(
        &mut self,
        goal: &Term,
        facts: &[Fact],
        applications: &[Application],
        depth: usize,
    ) -> Attempt {
        if self.substitutions == MAX_SUBSTITUTIONS {
            self.truncated = true;
            return Ok(None);
        }
        let mut predecessors = Vec::new();
        for equality in facts
            .iter()
            .filter(|fact| matches!(fact.term, Term::Equal(..)))
        {
            if let Some(proof) =
                self.substitution_candidates(goal, equality, facts, &mut predecessors, depth)?
            {
                return Ok(Some(proof));
            }
        }

        if applications
            .iter()
            .any(|plan| matches!(plan.conclusion, Term::Equal(..)))
        {
            let sites = self.substitution_sites(goal, depth)?;
            'plans: for plan in applications {
                let Term::Equal(left, right) = &plan.conclusion else {
                    continue;
                };
                for site in &sites {
                    if predecessors.len() == MAX_PREDECESSORS {
                        self.truncated = true;
                        break 'plans;
                    }
                    for side in [left, right] {
                        if let Some(proof) = self.visit_application(
                            plan,
                            side,
                            site,
                            facts,
                            depth,
                            &mut |search, fact, depth| {
                                search.substitution_candidates(
                                    goal,
                                    &fact,
                                    facts,
                                    &mut predecessors,
                                    depth,
                                )
                            },
                        )? {
                            return Ok(Some(proof));
                        }
                    }
                }
            }
        }

        for predecessor in predecessors {
            self.substitutions += 1;
            let evidence = self.branch(|search| search.prove(&predecessor.formula, depth));
            self.substitutions -= 1;
            if let Some(evidence) = evidence? {
                return Ok(Some(predecessor.prove(evidence)));
            }
        }
        self.substitute_argument(goal, facts, depth)
    }

    fn substitute_argument(
        &mut self,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Attempt {
        let Term::Apply(target_function, target_argument) = goal else {
            return Ok(None);
        };
        for fact in facts {
            let Term::Apply(function, argument) = &fact.term else {
                continue;
            };
            if attempt(compare(
                function,
                target_function,
                &mut self.kernel.work,
                depth,
            ))?
            .is_none()
            {
                continue;
            }
            // Congruence, arithmetic, and extensionality can establish an
            // equality that does not occur in any premise or application plan.
            let sort = self
                .kernel
                .types
                .of(argument, &mut self.kernel.work, depth)?;
            if !matches!(sort, Sort::Real | Sort::Arrow(..))
                && !matches!(
                    (argument.as_ref(), target_argument.as_ref()),
                    (Term::Apply(..), Term::Apply(..))
                )
            {
                continue;
            }
            let goal = Term::Equal(Arc::clone(argument), Arc::clone(target_argument));
            if let Some(equality) = self.branch(|search| search.prove(&goal, depth))? {
                return Ok(Some(Arc::new(Certificate::Substitute {
                    equality,
                    motive: function.as_ref().clone(),
                    evidence: Arc::clone(&fact.evidence),
                })));
            }
        }
        Ok(None)
    }

    fn substitution_sites(
        &mut self,
        goal: &Term,
        depth: usize,
    ) -> Check<Vec<Term>> {
        let mut queue = VecDeque::from([goal.clone()]);
        let mut terms = Vec::new();
        while let Some(term) = queue.pop_front() {
            if terms.len() == MAX_SITES {
                self.truncated = true;
                break;
            }
            self.kernel.work.spend(depth)?;
            if self.contains_witness(&terms, &term, depth)? {
                continue;
            }
            let _ = term.map_children(|child, _| {
                queue.push_back(child.clone());
                Ok(child.clone())
            })?;
            if attempt(self.kernel.types.of(&term, &mut self.kernel.work, depth))?.is_some() {
                terms.push(term);
            }
        }
        Ok(terms)
    }

    fn substitution_candidates(
        &mut self,
        goal: &Term,
        fact: &Fact,
        facts: &[Fact],
        predecessors: &mut Vec<Predecessor>,
        depth: usize,
    ) -> Attempt {
        let Term::Equal(left, right) = &fact.term else {
            return Ok(None);
        };
        let Some(sort) = attempt(self.kernel.types.of(left, &mut self.kernel.work, depth))? else {
            return Ok(None);
        };
        if attempt(compare(left, right, &mut self.kernel.work, depth))?.is_some() {
            return Ok(None);
        }
        for (old, new, proof) in [
            (left, right, Arc::clone(&fact.evidence)),
            (
                right,
                left,
                Arc::new(Certificate::Symmetry(Arc::clone(&fact.evidence))),
            ),
        ] {
            let mut occurrence = Occurrence::default();
            let body = occurrence.abstract_from(goal, new, 0, &mut self.kernel.work, depth)?;
            if occurrence.count == 0 {
                continue;
            }
            let mut possibilities = Vec::from([body]);
            if occurrence.count > 1 {
                self.truncated |= occurrence.count > MAX_PREDECESSORS;
                for only in 0..occurrence.count.min(MAX_PREDECESSORS) {
                    let mut occurrence = Occurrence {
                        count: 0,
                        only: Some(only),
                    };
                    possibilities.push(occurrence.abstract_from(
                        goal,
                        new,
                        0,
                        &mut self.kernel.work,
                        depth,
                    )?);
                }
            }
            for body in possibilities {
                let before = open(&body, old, &mut self.kernel.work, depth)?;
                let before = normalize(&before, &mut self.kernel.work, depth)?;
                if attempt(compare(&before, goal, &mut self.kernel.work, depth))?.is_some() {
                    continue;
                }
                let candidate = Predecessor {
                    formula: before,
                    motive: Term::lambda(sort.clone(), body),
                    equality: Arc::clone(&proof),
                };
                for premise in facts {
                    if attempt(compare(
                        &premise.term,
                        &candidate.formula,
                        &mut self.kernel.work,
                        depth,
                    ))?
                    .is_some()
                    {
                        return Ok(Some(candidate.prove(Arc::clone(&premise.evidence))));
                    }
                }
                if predecessors.len() == MAX_PREDECESSORS {
                    self.truncated = true;
                    continue;
                }
                let mut unique = true;
                for previous in predecessors.iter() {
                    if attempt(compare(
                        &previous.formula,
                        &candidate.formula,
                        &mut self.kernel.work,
                        depth,
                    ))?
                    .is_some()
                    {
                        unique = false;
                        break;
                    }
                }
                if unique {
                    predecessors.push(candidate);
                }
            }
        }
        Ok(None)
    }
}

/// A replacement site is under exactly `scope` binders of the original
/// formula. The new abstraction is outside all of them.
#[derive(Default)]
struct Occurrence {
    count: usize,
    only: Option<usize>,
}

impl Occurrence {
    fn abstract_from(
        &mut self,
        formula: &Term,
        term: &Term,
        scope: u32,
        work: &mut Work,
        depth: usize,
    ) -> Check<Term> {
        let depth = work.spend(depth)?;
        if attempt(compare(formula, term, work, depth))?.is_some() {
            let eligible = self.only.is_none_or(|only| only == self.count);
            self.count += 1;
            return Ok(if eligible {
                Term::Bound(scope)
            } else {
                formula.clone()
            });
        }
        formula.map_children(|child, binds| {
            self.abstract_from(child, term, scope + u32::from(binds), work, depth)
        })
    }
}
