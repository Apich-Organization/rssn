//! Search plans for the elimination rules of natural deduction.

mod join;

use super::super::pattern::marker;
use super::super::pattern::match_goal;
use super::super::pattern::might_match;
use super::super::syntax::Check;
use super::super::syntax::CheckError;
use super::super::syntax::Sort;
use super::super::syntax::Term;
use super::super::terms::compare;
use super::super::terms::convertible;
use super::super::terms::normalize;
use super::super::terms::open;
use super::super::terms::same_sort;
use super::super::verifier::Certificate;
use super::Fact;
use super::Proof;
use super::Search;
use super::attempt;
use std::collections::VecDeque;
use std::sync::Arc;

const MAX_PLANS: usize = 96;
const MAX_INSTANCES: usize = 24;
const MAX_WITNESS_CANDIDATES: usize = 24;

#[derive(Clone, Copy)]
enum Step {
    Instantiate,
    Apply,
    ProjectLeft,
    ProjectRight,
}

#[derive(Clone)]
pub(super) struct Application {
    source: Fact,
    steps: Vec<Step>,
    conditions: Vec<Term>,
    sorts: Vec<Sort>,
    pub(super) conclusion: Term,
}

#[derive(Default)]
pub(super) struct Applications {
    pub(super) direct: Vec<Application>,
    pub(super) equalities: Vec<Application>,
    pub(super) contradictions: Vec<Application>,
    cases: Vec<Application>,
}

enum CaseSource<'a> {
    Fact(&'a Fact),
    Application(&'a Application),
}

struct Instances<'a> {
    facts: &'a [Fact],
    remaining: usize,
    allow_guesses: bool,
    postponed_guesses: bool,
}

impl<'a> Instances<'a> {
    const fn new(
        facts: &'a [Fact],
        allow_guesses: bool,
    ) -> Self {
        Self {
            facts,
            remaining: MAX_INSTANCES,
            allow_guesses,
            postponed_guesses: false,
        }
    }
}

impl Application {
    fn new(source: &Fact) -> Self {
        Self {
            source: source.clone(),
            steps: Vec::new(),
            conditions: Vec::new(),
            sorts: Vec::new(),
            conclusion: source.term.clone(),
        }
    }

    fn after(
        mut self,
        step: Step,
        conclusion: Term,
    ) -> Self {
        self.steps.push(step);
        self.conclusion = conclusion;
        self
    }
}

impl Search<'_> {
    pub(super) fn applications(
        &mut self,
        facts: &[Fact],
        goal: &Term,
        depth: usize,
    ) -> Check<Applications> {
        let mut pending = facts
            .iter()
            .enumerate()
            .filter(|(_, fact)| matches!(fact.term, Term::Forall(..) | Term::Implies(..)))
            .map(|(index, fact)| (index, Application::new(fact)))
            .collect::<VecDeque<_>>();
        let mut source_work = vec![MAX_PLANS; facts.len()];
        let mut plans = Applications::default();
        while let Some((index, mut plan)) = pending.pop_front() {
            let Some(remaining) = source_work[index].checked_sub(1) else {
                self.truncated = true;
                continue;
            };
            source_work[index] = remaining;
            self.kernel.work.spend(depth)?;
            if !plan.steps.is_empty() {
                if might_match(
                    &plan.conclusion,
                    goal,
                    &plan.sorts,
                    &mut self.kernel.work,
                    depth,
                )? {
                    self.keep_plan(&mut plans.direct, &plan);
                }
                match plan.conclusion {
                    | Term::Equal(..) => self.keep_plan(&mut plans.equalities, &plan),
                    | Term::Falsehood => self.keep_plan(&mut plans.contradictions, &plan),
                    | Term::Exists(..) | Term::Or(..) => self.keep_plan(&mut plans.cases, &plan),
                    | _ => {},
                }
            }
            match plan.conclusion.clone() {
                | Term::Forall(sort, body) => {
                    let placeholder = marker(plan.sorts.len())?;
                    plan.sorts.push(sort);
                    let opened = open(&body, &placeholder, &mut self.kernel.work, depth)?;
                    pending.push_back((index, plan.after(Step::Instantiate, opened)));
                },
                | Term::Implies(premise, conclusion) => {
                    plan.conditions.push(premise.as_ref().clone());
                    pending
                        .push_back((index, plan.after(Step::Apply, conclusion.as_ref().clone())));
                },
                | Term::And(left, right) => {
                    pending.push_back((
                        index,
                        plan.clone().after(Step::ProjectLeft, left.as_ref().clone()),
                    ));
                    pending.push_back((
                        index,
                        plan.after(Step::ProjectRight, right.as_ref().clone()),
                    ));
                },
                | _ => {},
            }
        }
        Ok(plans)
    }

    fn keep_plan(
        &mut self,
        plans: &mut Vec<Application>,
        plan: &Application,
    ) {
        if plans.len() == MAX_PLANS {
            self.truncated = true;
        } else {
            plans.push(plan.clone());
        }
    }

    pub(super) fn prove_by_cases(
        &mut self,
        goal: &Term,
        facts: &[Fact],
        plans: &Applications,
        depth: usize,
    ) -> Check<Option<Proof>> {
        let mut sources = Vec::new();
        for fact in facts {
            if matches!(fact.term, Term::Exists(..) | Term::Or(..))
                && !self.already_split(&fact.term, depth)?
            {
                sources.push(CaseSource::Fact(fact));
            }
        }
        sources.extend(plans.cases.iter().map(CaseSource::Application));
        if sources.is_empty() {
            return Ok(None);
        }
        let mut targets = vec![goal];
        targets.extend(plans.direct.iter().flat_map(|plan| &plan.conditions));
        let mut relevant = Vec::new();
        let mut remaining = Vec::new();
        for source in sources {
            let (formula, sorts) = match &source {
                | CaseSource::Fact(fact) => (&fact.term, &[][..]),
                | CaseSource::Application(plan) => (&plan.conclusion, plan.sorts.as_slice()),
            };
            if self.relevant_case(formula, sorts, &targets, depth)? {
                relevant.push(source);
            } else {
                remaining.push(source);
            }
        }

        if !remaining.is_empty() && !self.schedule.allow_fallback() {
            remaining.clear();
        }
        if (relevant.is_empty() && remaining.is_empty()) || !self.schedule.can_split() {
            return Ok(None);
        }
        for source in relevant.into_iter().chain(remaining) {
            let proof = match source {
                | CaseSource::Fact(fact) => self.use_case_fact(fact, goal, depth)?,
                | CaseSource::Application(plan) => {
                    self.split_application(plan, goal, facts, depth)?
                },
            };
            if proof.is_some() {
                return Ok(proof);
            }
        }
        Ok(None)
    }

    fn relevant_case(
        &mut self,
        formula: &Term,
        sorts: &[Sort],
        targets: &[&Term],
        depth: usize,
    ) -> Check<bool> {
        let depth = self.kernel.work.spend(depth)?;
        match formula {
            | Term::Falsehood => return Ok(true),
            | Term::And(left, right) | Term::Or(left, right) => {
                return Ok(self.relevant_case(left, sorts, targets, depth)?
                    || self.relevant_case(right, sorts, targets, depth)?);
            },
            | Term::Forall(_, body) | Term::Exists(_, body) | Term::Implies(_, body) => {
                return self.relevant_case(body, sorts, targets, depth);
            },
            | _ => {},
        }
        for target in targets {
            if might_match(formula, target, sorts, &mut self.kernel.work, depth)? {
                return Ok(true);
            }
        }
        Ok(false)
    }

    pub(super) fn match_application(
        &mut self,
        plan: &Application,
        pattern: &Term,
        actual: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Check<Option<Fact>> {
        self.visit_application(plan, pattern, actual, facts, depth, &mut |_, fact, _| {
            Ok(Some(fact))
        })
    }

    pub(super) fn match_guided_application(
        &mut self,
        plan: &Application,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Check<(Option<Proof>, bool)> {
        let mut instances = Instances::new(facts, false);
        let proof = self.match_instance(
            plan,
            (&plan.conclusion, goal),
            &mut instances,
            depth,
            &mut |search, fact, depth| search.matches_goal(fact, goal, depth),
        )?;
        Ok((proof, instances.postponed_guesses))
    }

    pub(super) fn match_guessing_application(
        &mut self,
        plan: &Application,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Check<Option<Proof>> {
        self.visit_application(
            plan,
            &plan.conclusion,
            goal,
            facts,
            depth,
            &mut |search, fact, depth| search.matches_goal(fact, goal, depth),
        )
    }

    fn matches_goal(
        &mut self,
        fact: Fact,
        goal: &Term,
        depth: usize,
    ) -> Check<Option<Proof>> {
        Ok(
            attempt(convertible(&fact.term, goal, &mut self.kernel.work, depth))?
                .map(|()| fact.evidence),
        )
    }

    pub(super) fn visit_application<T>(
        &mut self,
        plan: &Application,
        pattern: &Term,
        actual: &Term,
        facts: &[Fact],
        depth: usize,
        continue_with: &mut impl FnMut(&mut Self, Fact, usize) -> Check<Option<T>>,
    ) -> Check<Option<T>> {
        self.match_instance(
            plan,
            (pattern, actual),
            &mut Instances::new(facts, true),
            depth,
            continue_with,
        )
    }

    fn match_instance<T>(
        &mut self,
        plan: &Application,
        (pattern, actual): (&Term, &Term),
        instances: &mut Instances<'_>,
        depth: usize,
        continue_with: &mut impl FnMut(&mut Self, Fact, usize) -> Check<Option<T>>,
    ) -> Check<Option<T>> {
        let Some(mut assignments) = attempt(match_goal(
            pattern,
            actual,
            &plan.sorts,
            &mut self.kernel.work,
            depth,
        ))?
        else {
            return Ok(None);
        };
        // A direct elimination with undetermined parameters can often be
        // solved as one conjunctive query. Retain the general recursive
        // search for guards requiring derivation rather than supplied facts.
        if !instances.allow_guesses
            && assignments.iter().any(Option::is_none)
            && (plan.conditions.len() > 1 || matches!(plan.conditions.first(), Some(Term::And(..))))
            && let Some(candidate) = self.branch(|search| {
                Ok(
                    attempt(search.joined_instance(plan, &assignments, instances.facts, depth))?
                        .flatten(),
                )
            })?
            && let Some(result) = continue_with(self, candidate, depth)?
        {
            return Ok(Some(result));
        }
        self.complete_application(plan, &mut assignments, instances, depth, continue_with)
    }

    pub(super) fn split_application(
        &mut self,
        plan: &Application,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Check<Option<Proof>> {
        let mut assignments = vec![None; plan.sorts.len()];
        let mut tried = Vec::new();
        self.complete_application(
            plan,
            &mut assignments,
            &mut Instances::new(facts, true),
            depth,
            &mut |search, fact, depth| {
                if search.contains_witness(&tried, &fact.term, depth)? {
                    return Ok(None);
                }
                tried.push(fact.term.clone());
                search.use_case_fact(&fact, goal, depth)
            },
        )
    }

    fn complete_application<T>(
        &mut self,
        plan: &Application,
        assignments: &mut [Option<Term>],
        instances: &mut Instances<'_>,
        depth: usize,
        continue_with: &mut impl FnMut(&mut Self, Fact, usize) -> Check<Option<T>>,
    ) -> Check<Option<T>> {
        let depth = self.kernel.work.spend(depth)?;
        let Some(index) = assignments.iter().position(Option::is_none) else {
            instances.remaining = instances
                .remaining
                .checked_sub(1)
                .ok_or(CheckError::Budget)?;
            return self.branch(|search| {
                match search.replay_application(plan, assignments, None, depth)? {
                    | Some(fact) => continue_with(search, fact, depth),
                    | None => Ok(None),
                }
            });
        };
        let mut proposed = self
            .condition_witnesses(plan, assignments, index, instances.facts, depth)?
            .into_iter();
        let mut fallback = None;
        let mut attempted = Vec::new();
        loop {
            let witness = if let Some(witness) = proposed.next() {
                witness
            } else {
                if !instances.allow_guesses {
                    instances.postponed_guesses = true;
                    break;
                }
                if fallback.is_none() {
                    fallback = Some(
                        self.witnesses(&plan.sorts[index], instances.facts, depth)?
                            .into_iter(),
                    );
                }
                let Some(witness) = fallback.as_mut().and_then(Iterator::next) else {
                    break;
                };
                witness
            };
            if self.contains_witness(&attempted, &witness, depth)? {
                continue;
            }
            if instances.remaining == 0 || attempted.len() == MAX_WITNESS_CANDIDATES {
                self.truncated = true;
                break;
            }
            attempted.push(witness.clone());
            assignments[index] = Some(witness);
            let result =
                self.complete_application(plan, assignments, instances, depth, continue_with);
            assignments[index] = None;
            if let Some(result) = result? {
                return Ok(Some(result));
            }
        }
        Ok(None)
    }

    fn condition_witnesses(
        &mut self,
        plan: &Application,
        assignments: &[Option<Term>],
        index: usize,
        facts: &[Fact],
        depth: usize,
    ) -> Check<Vec<Term>> {
        let mut candidates = Vec::new();
        let mut conditions = plan.conditions.iter().collect::<VecDeque<_>>();
        while let Some(condition) = conditions.pop_front() {
            self.kernel.work.spend(depth)?;
            if let Term::And(left, right) | Term::Or(left, right) = condition {
                conditions.extend([left.as_ref(), right.as_ref()]);
            }
            'fact: for fact in facts {
                let Some(values) = attempt(match_goal(
                    condition,
                    &fact.term,
                    &plan.sorts,
                    &mut self.kernel.work,
                    depth,
                ))?
                else {
                    continue;
                };
                let Some(value) = values[index].as_ref() else {
                    continue;
                };
                for (fixed, proposed) in assignments.iter().zip(&values) {
                    if let (Some(fixed), Some(proposed)) = (fixed, proposed)
                        && attempt(convertible(fixed, proposed, &mut self.kernel.work, depth))?
                            .is_none()
                    {
                        continue 'fact;
                    }
                }
                if !self.contains_witness(&candidates, value, depth)? {
                    if candidates.len() == MAX_WITNESS_CANDIDATES {
                        self.truncated = true;
                        return Ok(candidates);
                    }
                    candidates.push(value.clone());
                }
            }
        }
        Ok(candidates)
    }

    pub(super) fn contains_witness(
        &mut self,
        terms: &[Term],
        witness: &Term,
        depth: usize,
    ) -> Check<bool> {
        for term in terms {
            if attempt(compare(term, witness, &mut self.kernel.work, depth))?.is_some() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn replay_application(
        &mut self,
        plan: &Application,
        assignments: &[Option<Term>],
        supplied: Option<&[Proof]>,
        depth: usize,
    ) -> Check<Option<Fact>> {
        let mut guards = supplied.map(<[Proof]>::iter);
        let mut instance = plan.source.clone();
        let mut assignments = assignments.iter().flatten();
        for step in &plan.steps {
            self.kernel.work.spend(depth)?;
            let (conclusion, evidence): (Term, Proof) = match (step, instance.term) {
                | (Step::Instantiate, Term::Forall(sort, body)) => {
                    let witness = assignments.next().ok_or(CheckError::Rule)?;
                    let Some(actual) =
                        attempt(self.kernel.types.of(witness, &mut self.kernel.work, depth))?
                    else {
                        return Ok(None);
                    };
                    if attempt(same_sort(&sort, &actual, &mut self.kernel.work, depth))?.is_none() {
                        return Ok(None);
                    }
                    (
                        open(&body, witness, &mut self.kernel.work, depth)?,
                        Arc::new(Certificate::ForallElim(instance.evidence, witness.clone())),
                    )
                },
                | (Step::Apply, Term::Implies(premise, conclusion)) => {
                    let evidence = if let Some(guards) = &mut guards {
                        Arc::clone(guards.next().ok_or(CheckError::Rule)?)
                    } else if let Some(proof) = self.prove(&premise, depth)? {
                        proof
                    } else {
                        return Ok(None);
                    };
                    (
                        conclusion.as_ref().clone(),
                        Arc::new(Certificate::ImpliesElim(instance.evidence, evidence)),
                    )
                },
                | (Step::ProjectLeft, Term::And(left, _)) => {
                    (
                        left.as_ref().clone(),
                        Arc::new(Certificate::AndLeft(instance.evidence)),
                    )
                },
                | (Step::ProjectRight, Term::And(_, right)) => {
                    (
                        right.as_ref().clone(),
                        Arc::new(Certificate::AndRight(instance.evidence)),
                    )
                },
                | _ => return Ok(None),
            };
            instance = Fact {
                term: normalize(&conclusion, &mut self.kernel.work, depth)?,
                evidence,
            };
        }
        Ok(Some(instance))
    }
}
