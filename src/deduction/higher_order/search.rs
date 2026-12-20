//! Bounded candidate production. Results still go through natural deduction.

mod application;
mod equality;
mod ideal;
mod substitution;

use application::Application;

use std::collections::VecDeque;
use std::sync::Arc;

use super::pattern::marker;
use super::pattern::match_scoped;
use super::syntax::Check;
use super::syntax::CheckError;
use super::syntax::Goal;
use super::syntax::Limits;
use super::syntax::Sort;
use super::syntax::Term;
use super::syntax::Theory;
use super::terms::compare;
use super::terms::convertible;
use super::terms::normalize;
use super::terms::open;
use super::terms::same_sort;
use super::verifier::Certificate;
use super::verifier::Kernel;

const MAX_WITNESSES: usize = 24;
const MAX_FACTS: usize = 64;
const MAX_REUSABLE_FACTS: usize = 16;
const FOCUSED_CASE_LIMIT: usize = 8;

/// The bounded search did not return a checked proof.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum UnknownReason {
    /// Proof search or certificate replay reached a work or candidate limit.
    Budget,
    /// The bounded search strategies found no checked candidate.
    Unresolved,
}

/// The result of candidate search followed by independent replay.
#[derive(Clone, Debug)]
pub enum SearchResult {
    /// A certificate which passed the independent verifier.
    Proven(Arc<Certificate>),
    /// No checked conclusion within the supported strategies and budget.
    Unknown(UnknownReason),
}

pub(super) type EquivalenceHints = for<'a> fn(
    &'a [Term],
    &[Sort],
    &[(usize, usize)],
    &mut usize,
    usize,
) -> Check<crate::graph::higher_order::Closure<'a>>;

pub(super) type CheckedSearch<T> = Result<(Proof, T), UnknownReason>;

pub(super) fn discover<T>(
    theory: &Theory,
    goal: &Goal,
    limits: Limits,
    hint: EquivalenceHints,
    replay: fn(&Theory, &Goal, &Certificate, Limits) -> Check<T>,
) -> Check<CheckedSearch<T>> {
    let kernel = match Kernel::new(theory, goal, limits) {
        | Ok(kernel) => kernel,
        | Err(CheckError::Budget) => return Ok(Err(UnknownReason::Budget)),
        | Err(error) => return Err(error),
    };
    let mut search = Search {
        kernel,
        hint,
        ancestors: Vec::new(),
        split_sources: Vec::new(),
        next_eigen: 0,
        base_premises: goal.premises.len(),
        truncated: false,
        substitutions: 0,
        schedule: Schedule::new(limits.steps),
        reusable: Vec::new(),
    };
    let depth = search.kernel.work.depth;
    let certificate = match search.explore(&goal.conclusion, depth) {
        | Ok(Some(certificate)) => certificate,
        | Ok(None) => {
            let reason = if search.truncated {
                UnknownReason::Budget
            } else {
                UnknownReason::Unresolved
            };
            return Ok(Err(reason));
        },
        | Err(CheckError::Budget) => return Ok(Err(UnknownReason::Budget)),
        | Err(error) => return Err(error),
    };
    let replay_limit = Limits {
        steps: search.kernel.work.steps,
        depth: limits.depth,
    };
    match replay(theory, goal, &certificate, replay_limit) {
        | Ok(result) => Ok(Ok((certificate, result))),
        | Err(CheckError::Budget) => Ok(Err(UnknownReason::Budget)),
        | Err(_) => Ok(Err(UnknownReason::Unresolved)),
    }
}

#[derive(Clone)]
struct Fact {
    term: Term,
    evidence: Arc<Certificate>,
}

struct Search<'a> {
    kernel: Kernel<'a>,
    hint: EquivalenceHints,
    ancestors: Vec<(Term, usize, usize)>,
    split_sources: Vec<Term>,
    next_eigen: u32,
    base_premises: usize,
    truncated: bool,
    substitutions: usize,
    schedule: Schedule,
    reusable: Vec<Fact>,
}

type Proof = Arc<Certificate>;
type Attempt = Check<Option<Proof>>;

// First widen the number of cases whose consequences match the goal or its
// guards. A broader pass also tries other cases and undetermined witnesses.
// Every pass and the final replay spend from the same work budget.
enum Fallback {
    Focused,
    Postponed,
    Enabled,
}

struct Schedule {
    case_limit: usize,
    active_cases: usize,
    branch_steps: usize,
    postponed_cases: bool,
    postponed_work: bool,
    fallback: Fallback,
}

impl Schedule {
    fn new(steps: usize) -> Self {
        Self {
            case_limit: 0,
            active_cases: 0,
            branch_steps: (steps / 8).clamp(1024, 8192),
            postponed_cases: false,
            postponed_work: false,
            fallback: Fallback::Focused,
        }
    }

    const fn can_split(&mut self) -> bool {
        let allowed = self.active_cases < self.case_limit;
        self.postponed_cases |= !allowed;
        allowed
    }

    const fn allow_fallback(&mut self) -> bool {
        if matches!(self.fallback, Fallback::Enabled) {
            true
        } else {
            self.fallback = Fallback::Postponed;
            false
        }
    }

    fn broaden(
        &mut self,
        depth: usize,
        available: usize,
    ) -> bool {
        let more_work = self.postponed_work && self.branch_steps < available;
        let depth = if matches!(self.fallback, Fallback::Enabled) {
            depth
        } else {
            depth.min(FOCUSED_CASE_LIMIT)
        };
        let more_cases = self.postponed_cases && self.case_limit < depth;
        if more_work {
            self.branch_steps = self.branch_steps.saturating_mul(2);
        }
        if more_cases {
            self.case_limit = (self.case_limit * 2).max(1).min(depth);
        }
        if more_work || more_cases {
            return true;
        }
        if !matches!(self.fallback, Fallback::Enabled)
            && (matches!(self.fallback, Fallback::Postponed) || self.postponed_cases)
        {
            self.fallback = Fallback::Enabled;
            self.case_limit = 0;
            return true;
        }
        false
    }
}

fn attempt<T>(candidate: Check<T>) -> Check<Option<T>> {
    match candidate {
        | Ok(value) => Ok(Some(value)),
        | Err(CheckError::Budget) => Err(CheckError::Budget),
        | Err(_) => Ok(None),
    }
}

impl Search<'_> {
    fn explore(
        &mut self,
        goal: &Term,
        depth: usize,
    ) -> Attempt {
        loop {
            if let Some(proof) = self.prove(goal, depth)? {
                return Ok(Some(proof));
            }
            if !self.schedule.broaden(depth, self.kernel.work.steps) {
                self.truncated |= self.schedule.postponed_cases || self.schedule.postponed_work;
                return Ok(None);
            }
            self.schedule.postponed_cases = false;
            self.schedule.postponed_work = false;
        }
    }

    // Let other alternatives run before committing the remaining work to a
    // single witness, case split or backwards substitution.
    fn branch<T>(
        &mut self,
        explore: impl FnOnce(&mut Self) -> Check<Option<T>>,
    ) -> Check<Option<T>> {
        let reserved = self
            .kernel
            .work
            .steps
            .saturating_sub(self.schedule.branch_steps);
        self.kernel.work.steps -= reserved;
        let result = explore(self);
        self.kernel.work.steps += reserved;
        if matches!(result, Err(CheckError::Budget)) && reserved > 0 {
            self.schedule.postponed_work = true;
            return Ok(None);
        }
        result
    }

    fn fresh_eigen(&mut self) -> Check<u32> {
        let eigen = self.next_eigen;
        self.next_eigen = self.next_eigen.checked_add(1).ok_or(CheckError::Budget)?;
        Ok(eigen)
    }

    fn prove(
        &mut self,
        goal: &Term,
        depth: usize,
    ) -> Attempt {
        let depth = self.kernel.work.spend(depth)?;
        let goal = normalize(goal, &mut self.kernel.work, depth)?;
        let premises = self.kernel.premises.len();
        let eigen = self.kernel.types.eigen.len();
        for (prior, depth_premises, depth_eigen) in &self.ancestors {
            if premises == *depth_premises
                && eigen == *depth_eigen
                && attempt(compare(prior, &goal, &mut self.kernel.work, depth))?.is_some()
            {
                return Ok(None);
            }
        }
        self.ancestors.push((goal.clone(), premises, eigen));
        let result = self.prove_here(&goal, depth);
        self.ancestors.pop();
        result
    }

    fn prove_here(
        &mut self,
        goal: &Term,
        depth: usize,
    ) -> Attempt {
        let facts = self.facts(depth)?;
        for fact in &facts {
            if attempt(compare(&fact.term, goal, &mut self.kernel.work, depth))?.is_some() {
                return Ok(Some(Arc::clone(&fact.evidence)));
            }
            if matches!(fact.term, Term::Falsehood) {
                return Ok(Some(Arc::new(Certificate::FalseElim(
                    goal.clone(),
                    Arc::clone(&fact.evidence),
                ))));
            }
        }
        if let Some((context, claim)) = super::real::project(
            goal,
            &self.kernel.premises,
            &self.kernel.types,
            &mut self.kernel.work,
            depth,
        )? && let Some(evidence) = context.prove(&claim)
        {
            return Ok(Some(Arc::new(Certificate::OrderedReal {
                conclusion: goal.clone(),
                evidence,
            })));
        }
        // Guessing an existential witness is speculative. Give exact
        // instances of the premises a chance before opening that branch.
        let existential = matches!(goal, Term::Exists(..));
        if !existential && let Some(proof) = self.introduce(goal, &facts, depth)? {
            return Ok(Some(proof));
        }
        let applications = self.applications(&facts, goal, depth)?;
        let mut deferred = Vec::new();
        for plan in &applications.direct {
            let (proof, needs_guess) = self.match_guided_application(plan, goal, &facts, depth)?;
            if proof.is_some() {
                return Ok(proof);
            }
            if needs_guess {
                deferred.push(plan);
            }
        }
        if let Term::Equal(left, right) = goal
            && (matches!(left.as_ref(), Term::AddReal(..) | Term::MultiplyReal(..))
                || matches!(right.as_ref(), Term::AddReal(..) | Term::MultiplyReal(..))
                || facts.iter().any(|fact| {
                    matches!(&fact.term, Term::Equal(a,b) | Term::LessEqual(a,b)
                    if matches!(a.as_ref(), Term::MultiplyReal(..) | Term::AddReal(..))
                        || matches!(b.as_ref(), Term::MultiplyReal(..) | Term::AddReal(..)))
                }))
            && let Some(proof) = self.branch(|search| search.ideal(goal, &facts, depth))?
        {
            return Ok(Some(proof));
        }
        if existential && let Some(proof) = self.introduce(goal, &facts, depth)? {
            return Ok(Some(proof));
        }
        if !matches!(goal, Term::Equal(..))
            && let Some(proof) =
                self.branch(|search| search.transport_equivalent_fact(goal, &facts, depth))?
        {
            return Ok(Some(proof));
        }
        if matches!(goal, Term::Equal(..) | Term::Less(..) | Term::LessEqual(..))
            && let Some(proof) = self.branch(|search| search.exchange_real(goal, &facts, depth))?
        {
            return Ok(Some(proof));
        }
        if !matches!(goal, Term::Equal(..))
            && let Some(proof) =
                self.substitute_goal(goal, &facts, &applications.equalities, depth)?
        {
            return Ok(Some(proof));
        }
        if let Term::Equal(left, right) = goal {
            if let Some(proof) =
                self.equality_chain(left, right, &facts, &applications.equalities, depth)?
            {
                return Ok(Some(proof));
            }
            let can_generalize = matches!(left.as_ref(), Term::Lambda(..))
                || matches!(right.as_ref(), Term::Lambda(..))
                || facts
                    .iter()
                    .any(|fact| matches!(fact.term, Term::Forall(..)));
            if can_generalize && !self.already_split(goal, depth)? {
                self.split_sources.push(goal.clone());
                let result = self.extensional(left, right, depth);
                self.split_sources.pop();
                if let Some(proof) = result? {
                    return Ok(Some(proof));
                }
            }
            if let Some(proof) =
                self.substitute_goal(goal, &facts, &applications.equalities, depth)?
            {
                return Ok(Some(proof));
            }
        }
        for plan in &applications.contradictions {
            if let Some(proof) = self.split_application(plan, goal, &facts, depth)? {
                return Ok(Some(proof));
            }
        }
        if let Some(proof) = self.prove_by_cases(goal, &facts, &applications, depth)? {
            return Ok(Some(proof));
        }
        if !deferred.is_empty() && self.schedule.allow_fallback() {
            for plan in deferred {
                if let Some(proof) = self.match_guessing_application(plan, goal, &facts, depth)? {
                    return Ok(Some(proof));
                }
            }
        }
        Ok(None)
    }

    fn use_case_fact(
        &mut self,
        fact: &Fact,
        goal: &Term,
        depth: usize,
    ) -> Attempt {
        if matches!(fact.term, Term::Falsehood) {
            return Ok(Some(Arc::new(Certificate::FalseElim(
                goal.clone(),
                Arc::clone(&fact.evidence),
            ))));
        }
        if !matches!(fact.term, Term::Exists(..) | Term::Or(..))
            || self.already_split(&fact.term, depth)?
            || !self.schedule.can_split()
        {
            return Ok(None);
        }
        self.split_sources.push(fact.term.clone());
        self.schedule.active_cases += 1;
        let candidate = self.branch(|search| search.eliminate_cases(fact, goal, depth));
        self.schedule.active_cases -= 1;
        self.split_sources.pop();
        candidate
    }

    fn already_split(
        &mut self,
        source: &Term,
        depth: usize,
    ) -> Check<bool> {
        for opened in &self.split_sources {
            if attempt(compare(opened, source, &mut self.kernel.work, depth))?.is_some() {
                return Ok(true);
            }
        }
        Ok(false)
    }

    fn under_premise(
        &mut self,
        premise: Term,
        goal: &Term,
        depth: usize,
    ) -> Attempt {
        let reusable = self.reusable.len();
        self.kernel.premises.push(premise);
        let result = self.prove(goal, depth);
        self.kernel.premises.pop();
        self.reusable.truncate(reusable);
        result
    }

    fn under_eigen(
        &mut self,
        eigen: u32,
        sort: Sort,
        prove: impl FnOnce(&mut Self) -> Attempt,
    ) -> Attempt {
        let reusable = self.reusable.len();
        self.kernel.types.eigen.push((eigen, sort));
        let result = prove(self);
        self.kernel.types.eigen.pop();
        self.reusable.truncate(reusable);
        result
    }

    fn eliminate_cases(
        &mut self,
        fact: &Fact,
        goal: &Term,
        depth: usize,
    ) -> Attempt {
        match &fact.term {
            | Term::Exists(sort, body) => {
                let eigen = self.fresh_eigen()?;
                let premise = open(body, &Term::Eigen(eigen), &mut self.kernel.work, depth)?;
                let result = self.under_eigen(eigen, sort.clone(), |search| {
                    search.under_premise(premise, goal, depth)
                });
                Ok(result?.map(|body| {
                    Arc::new(Certificate::ExistsElim {
                        existential: Arc::clone(&fact.evidence),
                        eigen,
                        body,
                        conclusion: goal.clone(),
                    })
                }))
            },
            | Term::Or(a, b) => {
                let Some(left) = self.under_premise(a.as_ref().clone(), goal, depth)? else {
                    return Ok(None);
                };
                let Some(right) = self.under_premise(b.as_ref().clone(), goal, depth)? else {
                    return Ok(None);
                };
                Ok(Some(Arc::new(Certificate::OrElim {
                    choice: Arc::clone(&fact.evidence),
                    left,
                    right,
                    conclusion: goal.clone(),
                })))
            },
            | _ => Ok(None),
        }
    }

    fn extensional(
        &mut self,
        left: &Term,
        right: &Term,
        depth: usize,
    ) -> Attempt {
        let Sort::Arrow(domain, _) = self.kernel.types.of(left, &mut self.kernel.work, depth)?
        else {
            return Ok(None);
        };
        let eigen = self.fresh_eigen()?;
        let goal = left
            .clone()
            .apply(Term::Eigen(eigen))
            .equal(right.clone().apply(Term::Eigen(eigen)));
        let result = self.under_eigen(eigen, domain.as_ref().clone(), |search| {
            search.prove(&goal, depth)
        });
        Ok(result?.map(|body| {
            Arc::new(Certificate::Extensionality {
                left: left.clone(),
                right: right.clone(),
                eigen,
                body,
            })
        }))
    }

    fn facts(
        &mut self,
        depth: usize,
    ) -> Check<Vec<Fact>> {
        let mut pending = VecDeque::new();
        self.truncated |= self.kernel.premises.len() > MAX_FACTS;
        let outer = self.base_premises;
        let premises = self.kernel.premises.iter().enumerate();
        let ordered = premises.clone().skip(outer).chain(premises.take(outer));
        for (index, premise) in ordered.take(MAX_FACTS) {
            pending.push_back(Fact {
                term: premise.clone(),
                evidence: Arc::new(Certificate::Hypothesis(
                    u32::try_from(index).map_err(|_| CheckError::Budget)?,
                )),
            });
        }
        let capacity = MAX_FACTS - pending.len();
        pending.extend(self.reusable.iter().take(capacity).cloned());
        let capacity = MAX_FACTS - pending.len();
        self.truncated |= self.kernel.types.theory.theorems.len() > capacity;
        for (name, statement) in self.kernel.types.theory.theorems().take(capacity) {
            pending.push_back(Fact {
                term: statement.clone(),
                evidence: Arc::new(Certificate::Theorem(Arc::from(name))),
            });
        }
        let mut facts = Vec::new();
        while facts.len() < MAX_FACTS {
            let Some(mut item) = pending.pop_front() else {
                break;
            };
            item.term = normalize(&item.term, &mut self.kernel.work, depth)?;
            if let Term::And(left, right) = &item.term {
                pending.push_back(Fact {
                    term: left.as_ref().clone(),
                    evidence: Arc::new(Certificate::AndLeft(Arc::clone(&item.evidence))),
                });
                pending.push_back(Fact {
                    term: right.as_ref().clone(),
                    evidence: Arc::new(Certificate::AndRight(Arc::clone(&item.evidence))),
                });
            }
            facts.push(item);
        }
        self.truncated |= !pending.is_empty();
        Ok(facts)
    }

    fn introduce(
        &mut self,
        goal: &Term,
        facts: &[Fact],
        depth: usize,
    ) -> Attempt {
        match goal {
            | Term::Truth => Ok(Some(Arc::new(Certificate::Truth))),
            | Term::Forall(sort, body) => {
                let eigen = self.fresh_eigen()?;
                let instance = open(body, &Term::Eigen(eigen), &mut self.kernel.work, depth)?;
                let evidence =
                    self.under_eigen(eigen, sort.clone(), |search| search.prove(&instance, depth));
                Ok(evidence?.map(|body| {
                    Arc::new(Certificate::ForallIntro {
                        sort: sort.clone(),
                        eigen,
                        body,
                    })
                }))
            },
            | Term::Exists(sort, body) => {
                let proposed = self.equational_witness(sort, body, depth)?;
                let witnesses = proposed
                    .into_iter()
                    .chain(self.witnesses(sort, facts, depth)?);
                for witness in witnesses {
                    let instance = open(body, &witness, &mut self.kernel.work, depth)?;
                    if let Some(evidence) = self.branch(|search| search.prove(&instance, depth))? {
                        return Ok(Some(Arc::new(Certificate::ExistsIntro {
                            statement: goal.clone(),
                            witness,
                            evidence,
                        })));
                    }
                }
                Ok(None)
            },
            | Term::Implies(premise, consequent) => {
                let result = self.under_premise(premise.as_ref().clone(), consequent, depth);
                Ok(result?.map(|body| {
                    Arc::new(Certificate::ImpliesIntro(premise.as_ref().clone(), body))
                }))
            },
            | Term::And(left, right) => {
                let Some(left) = self.prove(left, depth)? else {
                    return Ok(None);
                };
                Ok(self
                    .prove(right, depth)?
                    .map(|right| Arc::new(Certificate::AndIntro(left, right))))
            },
            | Term::Or(left, right) => {
                if let Some(evidence) = self.prove(left, depth)? {
                    Ok(Some(Arc::new(Certificate::OrLeft(
                        evidence,
                        right.as_ref().clone(),
                    ))))
                } else {
                    Ok(self.prove(right, depth)?.map(|evidence| {
                        Arc::new(Certificate::OrRight(left.as_ref().clone(), evidence))
                    }))
                }
            },
            | Term::Equal(left, right) => {
                if attempt(convertible(left, right, &mut self.kernel.work, depth))?.is_some() {
                    return Ok(Some(Arc::new(Certificate::Convert(
                        Arc::new(Certificate::Reflexivity(left.as_ref().clone())),
                        goal.clone(),
                    ))));
                }
                Ok(None)
            },
            | _ => Ok(None),
        }
    }

    fn equational_witness(
        &mut self,
        sort: &Sort,
        body: &Term,
        depth: usize,
    ) -> Check<Option<Term>> {
        let pattern = open(body, &marker(0)?, &mut self.kernel.work, depth)?;
        let mut scope = 0_u32;
        let mut head = &pattern;
        loop {
            self.kernel.work.spend(depth)?;
            match head {
                | Term::Forall(_, body) => {
                    scope = scope.checked_add(1).ok_or(CheckError::Budget)?;
                    head = body;
                },
                | Term::Implies(_, conclusion) => head = conclusion,
                | _ => break,
            }
        }
        let Term::Equal(left, right) = head else {
            return Ok(None);
        };
        for (pattern, target) in [(left, right), (right, left)] {
            let Some(assignments) = attempt(match_scoped(
                pattern,
                target,
                std::slice::from_ref(sort),
                scope,
                &mut self.kernel.work,
                depth,
            ))?
            else {
                continue;
            };
            let Some(witness) = assignments.into_iter().next().flatten() else {
                continue;
            };
            let Some(actual) =
                attempt(self.kernel.types.of(&witness, &mut self.kernel.work, depth))?
            else {
                continue;
            };
            if attempt(same_sort(sort, &actual, &mut self.kernel.work, depth))?.is_some() {
                return Ok(Some(witness));
            }
        }
        Ok(None)
    }

    fn witnesses(
        &mut self,
        sort: &Sort,
        facts: &[Fact],
        depth: usize,
    ) -> Check<Vec<Term>> {
        let depth = self.kernel.work.spend(depth)?;
        let variables = self
            .kernel
            .types
            .eigen
            .iter()
            .rev()
            .map(|(id, _)| Term::Eigen(*id));
        let parameters = (0..self.kernel.types.parameters.len())
            .filter_map(|index| u32::try_from(index).ok())
            .map(Term::Parameter);
        let constants = self
            .kernel
            .types
            .theory
            .constants
            .keys()
            .map(|name| Term::constant(Arc::clone(name)));
        let mut declared = variables.chain(parameters).chain(constants);
        let mut seeds: VecDeque<_> = declared.by_ref().take(MAX_FACTS).collect();
        self.truncated |= declared.next().is_some();
        seeds.extend(facts.iter().map(|fact| fact.term.clone()));
        let mut results = Vec::new();
        for _ in 0..MAX_FACTS {
            let Some(term) = seeds.pop_front() else { break };
            if let Some(actual) =
                attempt(self.kernel.types.of(&term, &mut self.kernel.work, depth))?
                && attempt(same_sort(sort, &actual, &mut self.kernel.work, depth))?.is_some()
            {
                if !self.contains_witness(&results, &term, depth)? {
                    if results.len() == MAX_WITNESSES {
                        self.truncated = true;
                        break;
                    }
                    results.push(term);
                }
            } else {
                match term {
                    | Term::Apply(a, b)
                    | Term::Equal(a, b)
                    | Term::Implies(a, b)
                    | Term::And(a, b)
                    | Term::Or(a, b) => {
                        seeds.push_back(a.as_ref().clone());
                        seeds.push_back(b.as_ref().clone());
                    },
                    | _ => {},
                }
            }
        }
        self.truncated |= !seeds.is_empty();
        if let Sort::Arrow(domain, codomain) = sort
            && results.len() < MAX_WITNESSES
        {
            if attempt(same_sort(domain, codomain, &mut self.kernel.work, depth))?.is_some() {
                results.push(Term::lambda(domain.as_ref().clone(), Term::Bound(0)));
            }
            if results.is_empty() {
                let values = self.witnesses(codomain, facts, depth)?;
                self.truncated |= values.len() > 2;
                results.extend(
                    values
                        .into_iter()
                        .take(2)
                        .map(|witness| Term::lambda(domain.as_ref().clone(), witness)),
                );
            }
        }
        if results.is_empty() && *sort == Sort::Prop {
            results.push(Term::Truth);
        }
        Ok(results)
    }
}
