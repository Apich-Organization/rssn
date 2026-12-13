//! Explicit natural-deduction certificates. The kernel does not search.

use std::collections::BTreeSet;
use std::collections::HashMap;
use std::sync::Arc;

use crate::deduction::PremiseOrigin;

use super::syntax::Check;
use super::syntax::CheckError;
use super::syntax::Goal;
use super::syntax::Limits;
use super::syntax::Sort;
use super::syntax::Term;
use super::syntax::Theory;
use super::terms::Types;
use super::terms::Work;
use super::terms::check_sort;
use super::terms::close;
use super::terms::convertible;
use super::terms::normalize;
use super::terms::open;
use super::terms::same_sort;

/// One proof step with its explicit premises. The kernel verifies every step.
#[derive(Clone, Debug)]
pub enum Certificate {
    /// A hypothesis from the active sequent, indexed in declaration order.
    Hypothesis(u32),
    /// A closed theorem from the verified registry.
    Theorem(Arc<str>),
    /// Truth introduction.
    Truth,
    /// Derive the indicated proposition from a contradiction.
    FalseElim(Term, Arc<Self>),
    /// Prove a conjunction from its two conjuncts.
    AndIntro(Arc<Self>, Arc<Self>),
    /// Project the left conjunct.
    AndLeft(Arc<Self>),
    /// Project the right conjunct.
    AndRight(Arc<Self>),
    /// Prove a disjunction with evidence for its left alternative.
    OrLeft(Arc<Self>, Term),
    /// Prove a disjunction with evidence for its right alternative.
    OrRight(Term, Arc<Self>),
    /// Use a disjunction with a separate scoped proof for each alternative.
    OrElim {
        /// Evidence of the disjunction.
        choice: Arc<Self>,
        /// Evidence under the left case.
        left: Arc<Self>,
        /// Evidence under the right case.
        right: Arc<Self>,
        /// A shared conclusion independent of either individual case.
        conclusion: Term,
    },
    /// Discharge the given additional assumption as an implication.
    ImpliesIntro(Term, Arc<Self>),
    /// Apply an implication to evidence of its premise.
    ImpliesElim(Arc<Self>, Arc<Self>),
    /// Generalize over an arbitrary scoped variable of the given type.
    ForallIntro {
        /// Type of the bound variable.
        sort: Sort,
        /// Fresh rigid identity for this introduction.
        eigen: u32,
        /// Evidence checked with the eigenvariable in scope.
        body: Arc<Self>,
    },
    /// Instantiate a universal proposition with a typed witness.
    ForallElim(Arc<Self>, Term),
    /// Introduce the stated existential proposition with its witness and evidence.
    ExistsIntro {
        /// The existential formula to prove.
        statement: Term,
        /// The term interpreting its bound variable.
        witness: Term,
        /// Evidence at the proposed witness.
        evidence: Arc<Self>,
    },
    /// Derive a conclusion that cannot name the hidden witness.
    ExistsElim {
        /// Evidence that a witness exists.
        existential: Arc<Self>,
        /// Fresh rigid identity for the hidden witness.
        eigen: u32,
        /// Evidence using the hidden witness and its predicate.
        body: Arc<Self>,
        /// The resulting formula in the outer scope.
        conclusion: Term,
    },
    /// Prove a term equal to itself.
    Reflexivity(Term),
    /// Reverse a checked equality.
    Symmetry(Arc<Self>),
    /// Compose two equalities at their shared endpoint.
    Transitivity(Arc<Self>, Arc<Self>),
    /// Apply equal functions to equal arguments.
    Congruence(Arc<Self>, Arc<Self>),
    /// Functions are equal if they agree at an arbitrary argument.
    Extensionality {
        /// The first function.
        left: Term,
        /// The second function of the same type.
        right: Term,
        /// Fresh rigid identity for an arbitrary argument.
        eigen: u32,
        /// Evidence of equal values at this argument.
        body: Arc<Self>,
    },
    /// Replace the argument of a proposition along a checked equality.
    Substitute {
        /// Evidence relating the old and new argument.
        equality: Arc<Self>,
        /// The typed predicate to apply to either argument.
        motive: Term,
        /// Evidence for the motive at the old argument.
        evidence: Arc<Self>,
    },
    /// Recheck an ordered-real proof in the explicitly typed local scope.
    OrderedReal {
        /// The formula reconstructed from the typed terms.
        conclusion: Term,
        /// An independently replayable exact-real certificate.
        evidence: crate::deduction::Certificate,
    },
    /// Exact polynomial identity with checked equalities and nonzero factors.
    Polynomial(Arc<super::PolynomialIdentity>),
    /// Change the conclusion by typed beta conversion.
    Convert(Arc<Self>, Term),
    /// Classical proof by contradiction under the negated proposition.
    ByContradiction(Term, Arc<Self>),
}

/// Source dependencies recovered by successful certificate replay.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct Support {
    premises: BTreeSet<usize>,
    theorems: BTreeSet<Arc<str>>,
}

impl Support {
    /// Positions in the input sequent's premise list. Introduced local
    /// assumptions and hidden witnesses do not escape their proof scope.
    #[must_use]
    pub const fn premises(&self) -> &BTreeSet<usize> {
        &self.premises
    }

    /// Direct closed theorem references resolved during this replay.
    #[must_use]
    pub const fn theorems(&self) -> &BTreeSet<Arc<str>> {
        &self.theorems
    }
}

/// Replay a certificate under the declared hypotheses and work limits.
///
/// # Errors
/// Reports an ill-typed goal, a rejected proof step or an exhausted budget.
pub fn check(
    theory: &Theory,
    goal: &Goal,
    certificate: &Certificate,
    limits: Limits,
) -> Check<()> {
    let mut kernel = Kernel::new(theory, goal, limits)?;
    kernel.replay(goal, certificate)
}

/// Replay a certificate and recover the original premise occurrences it uses.
///
/// # Errors
/// Reports an ill-typed goal, a rejected proof step or an exhausted budget.
pub fn check_with_support(
    theory: &Theory,
    goal: &Goal,
    certificate: &Certificate,
    limits: Limits,
) -> Check<Support> {
    let mut kernel = Kernel::new(theory, goal, limits)?;
    kernel.support = Some(Support::default());
    kernel.replay(goal, certificate)?;
    kernel.support.ok_or(CheckError::Rule)
}

impl Theory {
    /// Extend the signature without introducing any equation or premise.
    ///
    /// # Errors
    /// Reports duplicate declarations and over-budget type descriptions.
    pub fn declare(
        &mut self,
        name: impl Into<Arc<str>>,
        sort: Sort,
    ) -> Check<()> {
        let name = name.into();
        if self.constants.contains_key(&name) {
            return Err(CheckError::Duplicate);
        }
        let mut work = Work::new(Limits::default());
        let depth = work.depth;
        check_sort(&sort, &mut work, depth)?;
        self.constants.insert(name, sort);
        Ok(())
    }

    /// Check a closed theorem before adding it to the registry.
    ///
    /// # Errors
    /// Reports duplicate names or a failed independent replay.
    pub fn register(
        &mut self,
        name: impl Into<Arc<str>>,
        statement: Term,
        certificate: &Certificate,
        limits: Limits,
    ) -> Check<()> {
        let name = name.into();
        if self.theorems.contains_key(&name) {
            return Err(CheckError::Duplicate);
        }
        let goal = Goal::closed(statement);
        check(self, &goal, certificate, limits)?;
        self.theorems.insert(name, goal.conclusion);
        Ok(())
    }
}

pub(super) struct Kernel<'a> {
    pub(super) types: Types<'a>,
    pub(super) premises: Vec<Term>,
    pub(super) work: Work,
    input_premises: usize,
    support: Option<Support>,
    // Only enabled inside replay, whose root owns the immutable proof DAG
    // for the entire call. Keys are never dereferenced or retained across
    // calls. A shallower remaining depth cannot reuse a deeper validation.
    replayed: Option<HashMap<(*const Certificate, usize), Term>>,
}

impl<'a> Kernel<'a> {
    pub(super) fn new(
        theory: &'a Theory,
        goal: &'a Goal,
        limits: Limits,
    ) -> Check<Self> {
        let mut work = Work::new(limits);
        let depth = work.depth;
        let types = Types {
            theory,
            parameters: &goal.parameters,
            eigen: Vec::new(),
        };
        for sort in &goal.parameters {
            check_sort(sort, &mut work, depth)?;
        }
        for premise in &goal.premises {
            types.proposition(premise, &mut work, depth)?;
        }
        types.proposition(&goal.conclusion, &mut work, depth)?;
        Ok(Self {
            types,
            premises: goal.premises.clone(),
            work,
            input_premises: goal.premises.len(),
            support: None,
            replayed: None,
        })
    }

    fn replay(
        &mut self,
        goal: &Goal,
        certificate: &Certificate,
    ) -> Check<()> {
        let depth = self.work.depth;
        self.replayed = Some(HashMap::new());
        let derived = self.infer(certificate, depth);
        self.replayed = None;
        convertible(&derived?, &goal.conclusion, &mut self.work, depth)
    }

    fn mark_premise(
        &mut self,
        index: usize,
    ) {
        if index < self.input_premises
            && let Some(support) = &mut self.support
        {
            support.premises.insert(index);
        }
    }

    fn under_premise(
        &mut self,
        premise: Term,
        body: &Certificate,
        depth: usize,
    ) -> Check<Term> {
        self.premises.push(premise);
        // Sibling alternatives can have identical hypothesis numbers and
        // different meanings. Their caches must be disjoint.
        let parent = self.replayed.as_mut().map(std::mem::take);
        let result = self.infer(body, depth);
        self.replayed = parent;
        self.premises.pop();
        result
    }

    fn with_eigen<T>(
        &mut self,
        id: u32,
        sort: Sort,
        depth: usize,
        action: impl FnOnce(&mut Self) -> Check<T>,
    ) -> Check<T> {
        if self.types.eigen.iter().any(|(known, _)| *known == id) {
            return Err(CheckError::Eigenvariable);
        }
        check_sort(&sort, &mut self.work, depth)?;
        self.types.eigen.push((id, sort));
        let parent = self.replayed.as_mut().map(std::mem::take);
        let result = action(self);
        self.replayed = parent;
        self.types.eigen.pop();
        result
    }

    fn normalized(
        &mut self,
        proof: &Certificate,
        depth: usize,
    ) -> Check<Term> {
        let statement = self.infer(proof, depth)?;
        normalize(&statement, &mut self.work, depth)
    }

    fn equality(
        &mut self,
        proof: &Certificate,
        depth: usize,
    ) -> Check<(Arc<Term>, Arc<Term>)> {
        if let Term::Equal(left, right) = self.normalized(proof, depth)? {
            Ok((left, right))
        } else {
            Err(CheckError::Rule)
        }
    }

    pub(super) fn infer(
        &mut self,
        proof: &Certificate,
        depth: usize,
    ) -> Check<Term> {
        let depth = self.work.spend(depth)?;
        let key = (std::ptr::from_ref(proof), depth);
        if let Some(known) = self.replayed.as_ref().and_then(|seen| seen.get(&key)) {
            return Ok(known.clone());
        }
        let conclusion = self.infer_rule(proof, depth)?;
        if let Some(seen) = &mut self.replayed {
            seen.insert(key, conclusion.clone());
        }
        Ok(conclusion)
    }

    fn infer_rule(
        &mut self,
        proof: &Certificate,
        depth: usize,
    ) -> Check<Term> {
        match proof {
            | Certificate::Hypothesis(index) => {
                let index = *index as usize;
                let premise = self
                    .premises
                    .get(index)
                    .cloned()
                    .ok_or(CheckError::Unbound)?;
                self.mark_premise(index);
                Ok(premise)
            },
            | Certificate::Theorem(name) => {
                let statement = self
                    .types
                    .theory
                    .theorem(name)
                    .cloned()
                    .ok_or(CheckError::Unbound)?;
                if let Some(support) = &mut self.support {
                    support.theorems.insert(Arc::clone(name));
                }
                Ok(statement)
            },
            | Certificate::Truth => Ok(Term::Truth),
            | Certificate::FalseElim(conclusion, contradiction) => {
                self.types.proposition(conclusion, &mut self.work, depth)?;
                let absurd = self.infer(contradiction, depth)?;
                convertible(&absurd, &Term::Falsehood, &mut self.work, depth)?;
                Ok(conclusion.clone())
            },
            | Certificate::AndIntro(a, b) => Ok(self.infer(a, depth)?.and(self.infer(b, depth)?)),
            | Certificate::AndLeft(evidence) | Certificate::AndRight(evidence) => {
                let Term::And(a, b) = self.normalized(evidence, depth)? else {
                    return Err(CheckError::Rule);
                };
                Ok(if matches!(proof, Certificate::AndLeft(_)) {
                    (*a).clone()
                } else {
                    (*b).clone()
                })
            },
            | Certificate::OrLeft(evidence, other) => {
                self.types.proposition(other, &mut self.work, depth)?;
                Ok(self.infer(evidence, depth)?.or(other.clone()))
            },
            | Certificate::OrRight(other, evidence) => {
                self.types.proposition(other, &mut self.work, depth)?;
                Ok(other.clone().or(self.infer(evidence, depth)?))
            },
            | Certificate::OrElim {
                choice,
                left,
                right,
                conclusion,
            } => {
                self.types.proposition(conclusion, &mut self.work, depth)?;
                let Term::Or(a, b) = self.normalized(choice, depth)? else {
                    return Err(CheckError::Rule);
                };
                let first = self.under_premise((*a).clone(), left, depth)?;
                let second = self.under_premise((*b).clone(), right, depth)?;
                convertible(&first, conclusion, &mut self.work, depth)?;
                convertible(&second, conclusion, &mut self.work, depth)?;
                Ok(conclusion.clone())
            },
            | Certificate::ImpliesIntro(premise, body) => {
                self.types.proposition(premise, &mut self.work, depth)?;
                Ok(premise
                    .clone()
                    .implies(self.under_premise(premise.clone(), body, depth)?))
            },
            | Certificate::ImpliesElim(main, premise) => {
                let Term::Implies(expected, conclusion) = self.normalized(main, depth)? else {
                    return Err(CheckError::Rule);
                };
                let supplied = self.infer(premise, depth)?;
                convertible(&expected, &supplied, &mut self.work, depth)?;
                Ok((*conclusion).clone())
            },
            | Certificate::ForallIntro { sort, eigen, body } => {
                let proved = self.with_eigen(*eigen, sort.clone(), depth, |kernel| {
                    kernel.infer(body, depth)
                })?;
                Ok(Term::forall(
                    sort.clone(),
                    close(&proved, *eigen, &mut self.work, depth)?,
                ))
            },
            | Certificate::ForallElim(main, witness) => {
                let Term::Forall(sort, body) = self.normalized(main, depth)? else {
                    return Err(CheckError::Rule);
                };
                let supplied = self.types.of(witness, &mut self.work, depth)?;
                same_sort(&sort, &supplied, &mut self.work, depth)?;
                open(&body, witness, &mut self.work, depth)
            },
            | Certificate::ExistsIntro {
                statement,
                witness,
                evidence,
            } => {
                self.types.proposition(statement, &mut self.work, depth)?;
                let Term::Exists(sort, body) = normalize(statement, &mut self.work, depth)? else {
                    return Err(CheckError::Rule);
                };
                let supplied = self.types.of(witness, &mut self.work, depth)?;
                same_sort(&sort, &supplied, &mut self.work, depth)?;
                let instance = open(&body, witness, &mut self.work, depth)?;
                let proved = self.infer(evidence, depth)?;
                convertible(&instance, &proved, &mut self.work, depth)?;
                Ok(statement.clone())
            },
            | Certificate::ExistsElim {
                existential,
                eigen,
                body,
                conclusion,
            } => {
                self.types.proposition(conclusion, &mut self.work, depth)?;
                let Term::Exists(sort, predicate) = self.normalized(existential, depth)? else {
                    return Err(CheckError::Rule);
                };
                self.with_eigen(*eigen, sort, depth, |kernel| {
                    let case = open(&predicate, &Term::Eigen(*eigen), &mut kernel.work, depth)?;
                    let derived = kernel.under_premise(case, body, depth)?;
                    convertible(&derived, conclusion, &mut kernel.work, depth)
                })?;
                Ok(conclusion.clone())
            },
            | Certificate::Reflexivity(term) => {
                self.types.of(term, &mut self.work, depth)?;
                Ok(term.clone().equal(term.clone()))
            },
            | Certificate::Symmetry(proof) => {
                let (left, right) = self.equality(proof, depth)?;
                Ok(Term::Equal(right, left))
            },
            | Certificate::Transitivity(first, second) => {
                let (left, middle) = self.equality(first, depth)?;
                let (intermediate, right) = self.equality(second, depth)?;
                convertible(&middle, &intermediate, &mut self.work, depth)?;
                Ok(Term::Equal(left, right))
            },
            | Certificate::Congruence(function, argument) => {
                let (left, right) = self.equality(function, depth)?;
                let (a, b) = self.equality(argument, depth)?;
                let statement = Term::Apply(left, a).equal(Term::Apply(right, b));
                self.types.proposition(&statement, &mut self.work, depth)?;
                Ok(statement)
            },
            | Certificate::Extensionality {
                left,
                right,
                eigen,
                body,
            } => {
                let result = left.clone().equal(right.clone());
                self.types.proposition(&result, &mut self.work, depth)?;
                let Sort::Arrow(sort, _) = self.types.of(left, &mut self.work, depth)? else {
                    return Err(CheckError::Type);
                };
                self.with_eigen(*eigen, (*sort).clone(), depth, |kernel| {
                    let expected = left
                        .clone()
                        .apply(Term::Eigen(*eigen))
                        .equal(right.clone().apply(Term::Eigen(*eigen)));
                    let proved = kernel.infer(body, depth)?;
                    convertible(&expected, &proved, &mut kernel.work, depth)
                })?;
                Ok(result)
            },
            | Certificate::Substitute {
                equality,
                motive,
                evidence,
            } => {
                let (left, right) = self.equality(equality, depth)?;
                let before = Term::Apply(Arc::new(motive.clone()), left);
                self.types.proposition(&before, &mut self.work, depth)?;
                let proof = self.infer(evidence, depth)?;
                convertible(&before, &proof, &mut self.work, depth)?;
                Ok(Term::Apply(Arc::new(motive.clone()), right))
            },
            | Certificate::OrderedReal { conclusion, evidence } => {
                self.types.proposition(conclusion, &mut self.work, depth)?;
                let statement = normalize(conclusion, &mut self.work, depth)?;
                let Some((context, claim)) = super::real::project(
                    &statement,
                    &self.premises,
                    &self.types,
                    &mut self.work,
                    depth,
                )?
                else {
                    return Err(CheckError::Rule);
                };
                if self.support.is_some() {
                    let traced = context
                        .check_with_support(&claim, evidence)
                        .ok_or(CheckError::Rule)?;
                    for used in traced.uses() {
                        if let PremiseOrigin::Lexical(index) = used.origin() {
                            self.mark_premise(
                                usize::try_from(index).map_err(|_| CheckError::Budget)?,
                            );
                        } else if let Some(support) = &mut self.support {
                            support.premises.extend(0..self.input_premises);
                        }
                    }
                } else if !context.check(&claim, evidence) {
                    return Err(CheckError::Rule);
                }
                Ok(conclusion.clone())
            },
            | Certificate::Polynomial(identity) => self.check_polynomial(identity, depth),
            | Certificate::Convert(evidence, conclusion) => {
                self.types.proposition(conclusion, &mut self.work, depth)?;
                let proved = self.infer(evidence, depth)?;
                convertible(&proved, conclusion, &mut self.work, depth)?;
                Ok(conclusion.clone())
            },
            | Certificate::ByContradiction(proposition, evidence) => {
                self.types.proposition(proposition, &mut self.work, depth)?;
                let complement = proposition.clone().implies(Term::Falsehood);
                let contradiction = self.under_premise(complement, evidence, depth)?;
                convertible(&contradiction, &Term::Falsehood, &mut self.work, depth)?;
                Ok(proposition.clone())
            },
        }
    }
}
