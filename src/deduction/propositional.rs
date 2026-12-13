//! Compositional propositions over the exact-real theory.
//!
//! Small covers use one contradiction per arithmetic case. For large
//! covers the checker replays a resolution DAG, rebuilding every initial
//! clause and checking every arithmetic conflict in this scope.

mod resolution;

pub(super) use resolution::Refutation;

use std::collections::BTreeSet;
use std::collections::HashSet;
use std::sync::Arc;

use super::Certificate;
use super::Comparison;
use super::Context;
use super::GeometricMajorant;
use super::MeasureContract;
use super::PremiseOrigin;
use super::PremiseUse;
use super::Proof;
use super::ProofSupport;
use super::Rational;
use super::linear;

const MAX_CASES: usize = 32;
const MAX_STEPS: usize = 4096;
const MAX_ATOMS: usize = 256;

/// A mathematical premise about an identified function. Its truth is
/// independent of a binding of that function's argument coordinates.
#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(
    clippy::large_enum_variant,
    reason = "The public analytic premise constructors take owned contracts and majorants. Recursive proposition links already share their children."
)]
pub enum AnalyticPredicate {
    /// Jointly continuously differentiable on the real plane.
    C1Binary(Arc<str>),
    /// Jointly continuous on the real plane.
    ContinuousBinary(Arc<str>),
    /// Jointly Borel measurable on the real plane, with finite real values.
    MeasurableBinary(Arc<str>),
    /// Jointly Borel measurable and Lebesgue absolutely integrable on
    /// the entire real plane.
    AbsolutelyIntegrableBinary(Arc<str>),
    /// Nonnegative at every point of the real plane.
    NonnegativeBinary(Arc<str>),
    /// Satisfies a uniform geometric bound on the specified interval.
    GeometricMajorant(GeometricMajorant),
    /// A lexical real Borel measure contract.
    Measure(MeasureContract),
}

impl AnalyticPredicate {
    /// The lexical identity of the subject of this proposition.
    #[must_use]
    pub fn function(&self) -> &str {
        match self {
            | Self::C1Binary(name)
            | Self::ContinuousBinary(name)
            | Self::MeasurableBinary(name)
            | Self::AbsolutelyIntegrableBinary(name)
            | Self::NonnegativeBinary(name) => name,
            | Self::GeometricMajorant(majorant) => majorant.function(),
            | Self::Measure(contract) => contract.name(),
        }
    }

    fn implies(
        &self,
        other: &Self,
    ) -> bool {
        self == other
            || matches!((self, other), (Self::C1Binary(a), Self::ContinuousBinary(b)) if a == b)
            || matches!((self, other), (Self::C1Binary(a) | Self::ContinuousBinary(a)
                | Self::AbsolutelyIntegrableBinary(a), Self::MeasurableBinary(b)) if a == b)
            || matches!((self, other), (Self::GeometricMajorant(a), Self::GeometricMajorant(b)) if a.implies(b))
            || matches!((self, other), (Self::Measure(a), Self::Measure(b)) if a.implies(b))
    }

    fn declaration<'a>(
        &self,
        context: &'a Context,
    ) -> Option<AnalyticDeclaration<'a>> {
        match self {
            | Self::C1Binary(name) => context.c1_binary.get(name).map(AnalyticDeclaration::C1),
            | Self::ContinuousBinary(name) | Self::MeasurableBinary(name) => {
                context
                    .continuous_binary
                    .get(name)
                    .map(AnalyticDeclaration::Continuous)
                    .or_else(|| context.c1_binary.get(name).map(AnalyticDeclaration::C1))
            },
            | Self::NonnegativeBinary(_)
            | Self::AbsolutelyIntegrableBinary(_)
            | Self::Measure(_) => None,
            | Self::GeometricMajorant(majorant) => {
                context
                    .geometric_majorants
                    .iter()
                    .find(|known| known.implies(majorant))
                    .map(AnalyticDeclaration::Majorant)
            },
        }
    }
}

enum AnalyticDeclaration<'a> {
    C1(&'a Arc<str>),
    Continuous(&'a Arc<str>),
    Majorant(&'a GeometricMajorant),
}

impl AnalyticDeclaration<'_> {
    fn predicate(self) -> Predicate {
        Predicate::Analytic(match self {
            | Self::C1(name) => AnalyticPredicate::C1Binary(Arc::clone(name)),
            | Self::Continuous(name) => AnalyticPredicate::ContinuousBinary(Arc::clone(name)),
            | Self::Majorant(majorant) => AnalyticPredicate::GeometricMajorant(majorant.clone()),
        })
    }
}

/// A proposition in the total exact-real model.
#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(
    clippy::large_enum_variant,
    reason = "The public premise API accepts analytic predicates by value. Recursive edges are already stored behind Arc."
)]
pub enum Predicate {
    /// A named scalar belongs to an exact domain.
    Domain(super::DomainClaim),
    /// A logical constant.
    Truth(bool),
    /// A scalar comparison.
    Comparison(Comparison),
    /// A declaration about an analytic function or a uniform bound.
    Analytic(AnalyticPredicate),
    /// An open user- or binding-registered predicate `name(args...)`.
    Custom {
        /// Predicate symbol name.
        name: Arc<str>,
        /// Predicate arguments.
        args: Vec<Arc<str>>,
    },
    /// Logical complement.
    Not(Arc<Self>),
    /// Both propositions hold.
    And(Arc<Self>, Arc<Self>),
    /// At least one proposition holds.
    Or(Arc<Self>, Arc<Self>),
}

impl From<Comparison> for Predicate {
    fn from(comparison: Comparison) -> Self {
        Self::Comparison(comparison)
    }
}

impl Predicate {
    /// Form a conjunction, folding a constant operand.
    #[must_use]
    pub fn and(
        self,
        other: Self,
    ) -> Self {
        match (self, other) {
            | (Self::Truth(false), _) | (_, Self::Truth(false)) => Self::Truth(false),
            | (Self::Truth(true), operand) | (operand, Self::Truth(true)) => operand,
            | (left, right) => Self::And(Arc::new(left), Arc::new(right)),
        }
    }

    /// Form a disjunction, folding a constant operand.
    #[must_use]
    pub fn or(
        self,
        other: Self,
    ) -> Self {
        match (self, other) {
            | (Self::Truth(true), _) | (_, Self::Truth(true)) => Self::Truth(true),
            | (Self::Truth(false), operand) | (operand, Self::Truth(false)) => operand,
            | (left, right) => Self::Or(Arc::new(left), Arc::new(right)),
        }
    }

    /// Form the logical complement.
    #[must_use]
    pub fn negate(&self) -> Self {
        match self {
            | Self::Truth(value) => Self::Truth(!value),
            | Self::Comparison(comparison) => Self::Comparison(comparison.negate()),
            | Self::Not(predicate) => predicate.as_ref().clone(),
            | Self::Domain(_)
            | Self::Analytic(_)
            | Self::Custom { .. }
            | Self::And(..)
            | Self::Or(..) => Self::Not(Arc::new(self.clone())),
        }
    }

    /// Interpret a judgment at exact bindings. Missing bindings leave a
    /// case undecided unless the other operand determines its truth value.
    #[must_use]
    pub fn evaluate(
        &self,
        binding: &impl Fn(&str) -> Option<Rational>,
    ) -> Option<bool> {
        fn evaluate(
            predicate: &Predicate,
            binding: &impl Fn(&str) -> Option<Rational>,
            fuel: &mut usize,
            depth: usize,
        ) -> Option<bool> {
            *fuel = fuel.checked_sub(1)?;
            let depth = depth.checked_sub(1)?;
            match predicate {
                | Predicate::Truth(value) => Some(*value),
                | Predicate::Analytic(_) | Predicate::Custom { .. } => None,
                | Predicate::Domain(claim) => {
                    Some(claim.domain().contains_rational(&binding(claim.symbol())?))
                },
                | Predicate::Comparison(comparison) => {
                    let value = comparison.form.evaluate(binding)?;
                    let order = value.cmp(&Rational::default());
                    Some(match comparison.relation {
                        | super::Relation::Eq => order.is_eq(),
                        | super::Relation::Ne => order.is_ne(),
                        | super::Relation::Lt => order.is_lt(),
                        | super::Relation::Le => order.is_le(),
                        | super::Relation::Gt => order.is_gt(),
                        | super::Relation::Ge => order.is_ge(),
                    })
                },
                | Predicate::Not(inner) => {
                    evaluate(inner, binding, fuel, depth).map(|value| !value)
                },
                | Predicate::And(left, right) | Predicate::Or(left, right) => {
                    let decisive = matches!(predicate, Predicate::Or(..));
                    let left = evaluate(left, binding, fuel, depth);
                    Predicate::evaluate_junction(decisive, left, || {
                        evaluate(right, binding, fuel, depth)
                    })
                },
            }
        }
        evaluate(self, binding, &mut { MAX_STEPS }, 128)
    }

    /// Combine partial truth values. True decides a disjunction, and false
    /// decides a conjunction, even when the other operand is unknown.
    pub(crate) fn evaluate_junction(
        decisive: bool,
        left: Option<bool>,
        right: impl FnOnce() -> Option<bool>,
    ) -> Option<bool> {
        if left == Some(decisive) {
            return left;
        }
        let right = right();
        if right == Some(decisive) || left.is_some() {
            right
        } else {
            None
        }
    }

    pub(super) fn collect_symbols(
        &self,
        names: &mut BTreeSet<Arc<str>>,
    ) {
        self.visit_atoms(|atom| {
            match atom {
                | Self::Comparison(comparison) => comparison.form.collect_symbols(names),
                | Self::Domain(claim) => {
                    names.insert(Arc::clone(claim.name()));
                },
                | _ => {},
            }
        });
    }

    pub(super) fn visit_atoms<'a>(
        &'a self,
        mut visit: impl FnMut(&'a Self),
    ) {
        let mut seen = HashSet::new();
        let mut pending = vec![self];
        while let Some(node) = pending.pop() {
            if !seen.insert(std::ptr::from_ref(node)) {
                continue;
            }
            match node {
                | Self::Truth(_)
                | Self::Comparison(_)
                | Self::Domain(_)
                | Self::Analytic(_)
                | Self::Custom { .. } => visit(node),
                | Self::Not(predicate) => pending.push(predicate),
                | Self::And(left, right) | Self::Or(left, right) => {
                    pending.extend([left.as_ref(), right.as_ref()]);
                },
            }
        }
    }

    /// Weaken to the information that can still be used while coordinates
    /// vary. In negation-normal form, every erased literal becomes true.
    /// This preserves independent conjuncts without selecting either arm
    /// of an uncertain disjunction.
    pub(super) fn independent_of(
        &self,
        varying: &BTreeSet<Arc<str>>,
    ) -> Self {
        let mut fuel = MAX_STEPS;
        self.weaken(Some(varying), true, &mut fuel, 128)
    }

    pub(super) fn without_point_facts(&self) -> Self {
        self.weaken(None, true, &mut { MAX_STEPS }, 128)
    }

    fn weaken(
        &self,
        varying: Option<&BTreeSet<Arc<str>>>,
        asserted: bool,
        fuel: &mut usize,
        depth: usize,
    ) -> Self {
        let Some(remaining) = fuel.checked_sub(1) else {
            return Self::Truth(true);
        };
        *fuel = remaining;
        if depth == 0 {
            return Self::Truth(true);
        }
        match self {
            | Self::Truth(value) => Self::Truth(*value == asserted),
            | Self::Analytic(property) => {
                let literal = Self::Analytic(property.clone());
                if asserted {
                    literal
                } else {
                    literal.negate()
                }
            },
            | Self::Custom { name, args } => {
                let literal = Self::Custom {
                    name: Arc::clone(name),
                    args: args.clone(),
                };
                if asserted {
                    literal
                } else {
                    literal.negate()
                }
            },
            | Self::Domain(claim) => {
                if varying.is_none_or(|varying| varying.contains(claim.name())) {
                    Self::Truth(true)
                } else if asserted {
                    self.clone()
                } else {
                    self.negate()
                }
            },
            | Self::Comparison(term) => {
                let mut symbols = BTreeSet::new();
                term.form.collect_symbols(&mut symbols);
                if varying.is_none_or(|varying| !symbols.is_disjoint(varying)) {
                    Self::Truth(true)
                } else if asserted {
                    Self::Comparison(term.clone())
                } else {
                    Self::Comparison(term.negate())
                }
            },
            | Self::Not(term) => term.weaken(varying, !asserted, fuel, depth - 1),
            | Self::And(left, right) | Self::Or(left, right) => {
                let a = left.weaken(varying, asserted, fuel, depth - 1);
                let b = right.weaken(varying, asserted, fuel, depth - 1);
                if matches!(self, Self::And(..)) == asserted {
                    a.and(b)
                } else {
                    a.or(b)
                }
            },
        }
    }
}

type UseIndex = Option<usize>;
type Pending<'a> = Vec<(&'a Predicate, bool, UseIndex)>;
type AnalyticLiteral<'a> = (&'a AnalyticPredicate, bool, UseIndex);
type DomainLiteral<'a> = (&'a super::DomainClaim, bool, UseIndex);
type CustomLiteral<'a> = (&'a Predicate, bool, UseIndex);

#[derive(Clone)]
struct Case<'a> {
    hypotheses: Vec<Comparison>,
    analytic: Vec<AnalyticLiteral<'a>>,
    domains: Vec<DomainLiteral<'a>>,
    custom: Vec<CustomLiteral<'a>>,
    pending: Pending<'a>,
    sources: Option<Vec<UseIndex>>,
}

impl<'a> Case<'a> {
    fn new(
        context: &'a Context,
        goal: Option<&'a Predicate>,
        mut trace: Option<&mut CasesTrace>,
    ) -> Self {
        let mut pending: Pending<'_> = context
            .predicates
            .iter()
            .rev()
            .map(|premise| {
                let source = trace
                    .as_mut()
                    .map(|trace| trace.register(context.premise_use(premise), false));
                (premise, true, source)
            })
            .collect();
        if let Some(goal) = goal {
            pending.insert(0, (goal, false, None));
        }
        let sources = trace.as_mut().map(|trace| {
            context
                .assumptions
                .iter()
                .map(|premise| {
                    Some(trace.register(context.premise_use(&premise.clone().into()), false))
                })
                .collect()
        });
        Self {
            hypotheses: context.assumptions.clone(),
            analytic: Vec::new(),
            domains: Vec::new(),
            custom: Vec::new(),
            pending,
            sources,
        }
    }

    const fn atom_count(&self) -> usize {
        self.hypotheses.len() + self.analytic.len() + self.domains.len() + self.custom.len()
    }

    fn domain_conflict(
        &self,
        context: &Context,
        claim: &super::DomainClaim,
        asserted: bool,
        source: UseIndex,
        trace: Option<&mut CasesTrace>,
    ) -> bool {
        if let Some(&(_, _, other)) = self.domains.iter().find(|&&(other, positive, _)| {
            positive != asserted
                && if positive {
                    other.implies(claim)
                } else {
                    claim.implies(other)
                }
        }) {
            if let Some(trace) = trace {
                trace.close(source);
                trace.close(other);
            }
            return true;
        }
        if !asserted
            && let super::DomainClaim::Real(name) = claim
            && let Some(position) = self
                .hypotheses
                .iter()
                .position(|row| row.form.uses_symbol(name))
        {
            if let Some(trace) = trace {
                trace.close(source);
                trace.close(self.sources.as_ref().and_then(|sources| sources[position]));
            }
            return true;
        }

        if !asserted && let Some(declaration) = context.use_domain_declaration(claim) {
            if let Some(trace) = trace {
                trace.close(source);
                trace.closed.insert_domain(declaration);
            }
            return true;
        }
        false
    }

    fn comparison_conflict(
        &self,
        assertion: &Comparison,
        source: UseIndex,
        trace: Option<&mut CasesTrace>,
    ) -> bool {
        let conflict = self.domains.iter().find(|&&(claim, asserted, _)| {
            !asserted && matches!(claim, super::DomainClaim::Real(name) if assertion.form.uses_symbol(name))
        });
        let Some(&(_, _, conflict)) = conflict else {
            return false;
        };
        if let Some(trace) = trace {
            trace.close(source);
            trace.close(conflict);
        }
        true
    }

    fn analytic_conflict(
        &self,
        context: &Context,
        property: &AnalyticPredicate,
        asserted: bool,
        source: UseIndex,
        trace: Option<&mut CasesTrace>,
    ) -> bool {
        if let Some(&(_, _, other)) = self.analytic.iter().find(|&&(other, positive, _)| {
            positive != asserted
                && if positive {
                    other.implies(property)
                } else {
                    property.implies(other)
                }
        }) {
            if let Some(trace) = trace {
                trace.close(source);
                trace.close(other);
            }
            return true;
        }
        if !asserted && let Some(declaration) = property.declaration(context) {
            if let Some(trace) = trace {
                trace.close(source);
                let premise = declaration.predicate();
                trace.closed.insert(PremiseUse::new(
                    PremiseOrigin::Ambient,
                    premise.clone(),
                    premise,
                ));
            }
            return true;
        }
        false
    }
}

struct TrackedUse {
    used: PremiseUse,
    branched: bool,
}

#[derive(Default)]
struct CasesTrace {
    uses: Vec<TrackedUse>,
    remaining: Vec<Vec<UseIndex>>,
    closed: ProofSupport,
}

impl CasesTrace {
    fn register(
        &mut self,
        used: PremiseUse,
        branched: bool,
    ) -> usize {
        let index = self.uses.len();
        self.uses.push(TrackedUse { used, branched });
        index
    }

    fn project(
        &mut self,
        index: usize,
        predicate: &Predicate,
        asserted: bool,
    ) -> usize {
        let tracked = &self.uses[index];
        if tracked.branched {
            return index;
        }
        let required = if asserted {
            predicate.clone()
        } else {
            predicate.negate()
        };
        self.register(tracked.used.projected(required), false)
    }

    fn branch(
        &mut self,
        index: usize,
    ) -> usize {
        let tracked = &self.uses[index];
        if tracked.branched {
            index
        } else {
            self.register(tracked.used.clone(), true)
        }
    }

    fn close(
        &mut self,
        index: UseIndex,
    ) {
        if let Some(index) = index {
            self.closed.insert(self.uses[index].used.clone());
        }
    }
}

/// Build the canonical cover of the assumptions and the negated goal.
/// A syntactically false Boolean leaf closes without an arithmetic
/// obligation. Arithmetic contradictions are left for the linear checker.
fn cases(
    context: &Context,
    goal: Option<&Predicate>,
    mut trace: Option<&mut CasesTrace>,
) -> Option<Vec<Vec<Comparison>>> {
    if context.assumptions.len() > MAX_ATOMS || context.predicates.len() > MAX_STEPS {
        return None;
    }
    let mut alternatives = vec![Case::new(context, goal, trace.as_deref_mut())];
    let mut finished = Vec::new();
    let mut fuel = MAX_STEPS;
    'case: while let Some(mut case) = alternatives.pop() {
        while let Some((predicate, asserted, source)) = case.pending.pop() {
            fuel = fuel.checked_sub(1)?;
            match predicate {
                | Predicate::Truth(value) if *value != asserted => {
                    if let Some(trace) = &mut trace {
                        trace.close(source);
                    }
                    continue 'case;
                },
                | Predicate::Truth(_) => {},
                | Predicate::Comparison(comparison) => {
                    if case.comparison_conflict(comparison, source, trace.as_deref_mut()) {
                        continue 'case;
                    }
                    let literal = if asserted {
                        comparison.clone()
                    } else {
                        comparison.negate()
                    };
                    if case.atom_count() >= MAX_ATOMS {
                        return None;
                    }
                    case.hypotheses.push(literal);
                    if let Some(rows) = &mut case.sources {
                        rows.push(source);
                    }
                },
                | Predicate::Domain(claim) => {
                    if case.domain_conflict(context, claim, asserted, source, trace.as_deref_mut())
                    {
                        continue 'case;
                    }
                    if case.atom_count() >= MAX_ATOMS {
                        return None;
                    }
                    case.domains.push((claim, asserted, source));
                },
                | Predicate::Analytic(property) => {
                    if case.analytic_conflict(
                        context,
                        property,
                        asserted,
                        source,
                        trace.as_deref_mut(),
                    ) {
                        continue 'case;
                    }
                    if case.atom_count() >= MAX_ATOMS {
                        return None;
                    }
                    case.analytic.push((property, asserted, source));
                },
                | Predicate::Custom { .. } => {
                    if let Some(&(_, _, other)) =
                        case.custom.iter().find(|&&(other_pred, positive, _)| {
                            positive != asserted && other_pred == predicate
                        })
                    {
                        if let Some(trace) = &mut trace {
                            trace.close(source);
                            trace.close(other);
                        }
                        continue 'case;
                    }
                    if case.atom_count() >= MAX_ATOMS {
                        return None;
                    }
                    case.custom.push((predicate, asserted, source));
                },
                | Predicate::Not(inner) => {
                    let source = source
                        .zip(trace.as_deref_mut())
                        .map(|(source, trace)| trace.project(source, inner, !asserted));
                    case.pending.push((inner, !asserted, source));
                },
                | Predicate::And(left, right) | Predicate::Or(left, right) => {
                    if matches!(predicate, Predicate::And(..)) == asserted {
                        let mut project = |part| {
                            source
                                .zip(trace.as_deref_mut())
                                .map(|(source, trace)| trace.project(source, part, asserted))
                        };
                        let right_source = project(right.as_ref());
                        let left_source = project(left.as_ref());
                        case.pending.extend([
                            (right.as_ref(), asserted, right_source),
                            (left.as_ref(), asserted, left_source),
                        ]);
                    } else {
                        if alternatives.len() + finished.len() + 2 > MAX_CASES {
                            return None;
                        }
                        // A split derives both alternatives only under the
                        // original disjunction. Neither arm is a guard on its own.
                        let source = source
                            .zip(trace.as_deref_mut())
                            .map(|(source, trace)| trace.branch(source));
                        let mut other = case.clone();
                        other.pending.push((right, asserted, source));
                        alternatives.push(other);
                        case.pending.push((left, asserted, source));
                    }
                },
            }
        }
        if let (Some(trace), Some(rows)) = (&mut trace, case.sources) {
            trace.remaining.push(rows);
        }
        finished.push(case.hypotheses);
    }
    Some(finished)
}

// A product of disequalities can overflow the linear checker's case
// cover even without a single explicit logical connective.
pub(super) fn large_scalar_cover(
    context: &Context,
    negated: Option<&Comparison>,
) -> bool {
    context
        .assumptions
        .iter()
        .chain(negated)
        .filter(|c| c.relation == super::Relation::Ne)
        .nth(MAX_CASES.ilog2() as usize)
        .is_some()
}

// Predict the Cartesian blow-up before allocating the first copy of
// the hypotheses. Count only independent top-level choices. If a
// declaration would close some of them for free, the old cover may
// still be cheaper and remains available on an unsuccessful search.
fn wide(
    context: &Context,
    goal: Option<&Predicate>,
) -> bool {
    let mut budget = MAX_STEPS;
    let mut splits = context
        .assumptions
        .iter()
        .filter(|c| c.relation == super::Relation::Ne)
        .count();
    let mut stack = Vec::new();
    for (p, sign) in context
        .predicates
        .iter()
        .map(|p| (p, true))
        .chain(goal.map(|g| (g, false)))
    {
        stack.push((p, sign));
        while let Some((p, sign)) = stack.pop() {
            if budget == 0 {
                return true;
            }
            budget = budget.saturating_sub(1);
            match p {
                | Predicate::Not(inner) => stack.push((inner.as_ref(), !sign)),
                | Predicate::And(a, b) | Predicate::Or(a, b) => {
                    if matches!(p, Predicate::And(..)) == sign {
                        stack.extend([(a.as_ref(), sign), (b.as_ref(), sign)]);
                    } else {
                        splits = splits.saturating_add(1);
                    }
                },
                | Predicate::Comparison(c)
                    if matches!(
                        (c.relation, sign),
                        (super::Relation::Ne, true) | (super::Relation::Eq, false)
                    ) =>
                {
                    splits = splits.saturating_add(1);
                },
                | _ => {},
            }
            if splits > MAX_CASES.ilog2() as usize {
                return true;
            }
        }
    }
    splits > MAX_CASES.ilog2() as usize
}

pub(super) fn search(
    context: &Context,
    goal: Option<&Predicate>,
) -> Option<Certificate> {
    let prior = wide(context, goal);
    if prior && let Some(proof) = resolution::prove(context, goal) {
        return Some(proof);
    }
    let Some(cover) = cases(context, goal, None) else {
        return if prior {
            None
        } else {
            resolution::prove(context, goal)
        };
    };
    let mut fuel = linear::MAX_COMBINATIONS;
    let mut evidence = Vec::with_capacity(cover.len());
    for case in &cover {
        if let Some(proof) = linear::search_with_fuel(case, None, &mut fuel) {
            evidence.push(proof);
        } else {
            // Disequalities split inside the arithmetic checker. Move them
            // to Boolean search when their product would exhaust its cover.
            if !prior && case.iter().any(|row| row.relation == super::Relation::Ne) {
                return resolution::prove(context, goal);
            }
            return None;
        }
    }
    Some(Certificate(Proof::PropositionalCases(evidence)))
}

pub(super) fn check(
    context: &Context,
    goal: Option<&Predicate>,
    evidence: &[Certificate],
) -> bool {
    cases(context, goal, None).is_some_and(|cases| {
        cases.len() == evidence.len()
            && cases
                .iter()
                .zip(evidence)
                .all(|(case, certificate)| linear::check(case, None, certificate))
    })
}

pub(super) fn check_with_support(
    context: &Context,
    goal: Option<&Predicate>,
    evidence: &[Certificate],
) -> Option<ProofSupport> {
    let mut trace = CasesTrace::default();
    let cases = cases(context, goal, Some(&mut trace))?;
    if cases.len() != evidence.len() || cases.len() != trace.remaining.len() {
        return None;
    }
    let CasesTrace {
        uses,
        remaining,
        closed: mut support,
    } = trace;
    for ((case, sources), evidence) in cases.iter().zip(remaining).zip(evidence) {
        if sources.len() != case.len()
            || !linear::check_with_usage(case, None, evidence, |index| {
                if let Some(Some(source)) = sources.get(index) {
                    support.insert(uses[*source].used.clone());
                }
            })
        {
            return None;
        }
    }
    Some(support)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Context;
    use crate::deduction::Rational;
    use crate::deduction::RealForm;
    use crate::deduction::Relation;

    fn compare(
        symbol: &str,
        relation: Relation,
        value: i64,
    ) -> Comparison {
        Comparison::new(
            RealForm::symbol(symbol),
            relation,
            &RealForm::constant(Rational::from_integer(value.into())),
        )
    }

    #[test]
    fn analytic_hypotheses_respect_disjunctions_identity_and_replay() {
        let c1 = Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::from("f")));
        let continuous = Predicate::Analytic(AnalyticPredicate::ContinuousBinary(Arc::from("f")));
        let other_function =
            Predicate::Analytic(AnalyticPredicate::ContinuousBinary(Arc::from("f#other")));
        let positive: Predicate = compare("x", Relation::Gt, 0).into();
        let alternative = Context::default().assuming_predicate(c1.clone().or(positive.clone()));
        assert!(alternative.prove_predicate(&continuous).is_none());
        let narrowed = alternative.clone().assuming_predicate(positive.negate());
        let proof = narrowed
            .prove_predicate(&continuous)
            .expect("closed analytic and scalar cases");
        assert!(narrowed.check_predicate(&continuous, &proof));
        assert!(!narrowed.check_predicate(&other_function, &proof));
        assert!(!alternative.check_predicate(&continuous, &proof));
        assert!(
            Context::default()
                .assuming_predicate(c1)
                .assuming_predicate(continuous.negate())
                .contradiction()
                .is_some()
        );
    }

    #[test]
    fn verifies_every_branch_of_a_disjunctive_real_premise() {
        let above_one = compare("x", Relation::Gt, 1);
        let above_two = compare("x", Relation::Gt, 2);
        let above_zero = compare("x", Relation::Gt, 0);
        let premise = Predicate::from(above_one.clone()).or(above_two.into());
        let scope = Context::default().assuming_predicate(premise);
        let proof = scope
            .prove(&above_zero)
            .expect("both alternatives imply the target");
        assert!(scope.check(&above_zero, &proof));
        assert!(!Context::default().check(&above_zero, &proof));
        let Certificate(Proof::PropositionalCases(mut cases)) = proof else {
            panic!("the proof must enumerate the two alternatives");
        };
        assert_eq!(cases.len(), 2);
        cases.pop();
        assert!(!scope.check(&above_zero, &Certificate(Proof::PropositionalCases(cases))));

        assert!(
            Context::default()
                .assuming_predicate(Predicate::from(above_one).or(Predicate::from(compare(
                    "x",
                    Relation::Lt,
                    -1
                ))))
                .prove(&above_zero)
                .is_none()
        );
    }

    #[test]
    fn projects_conjunctions_and_preserves_the_scope_model() {
        let positive_x = compare("x", Relation::Gt, 0);
        let positive_y = compare("y", Relation::Gt, 0);
        let mut scope = Context::default()
            .assuming_predicate(Predicate::from(positive_x.clone()).and(positive_y.clone().into()));
        scope.remove_point_facts(Some(&BTreeSet::from([Arc::from("x")])));
        assert!(scope.declares_real("x"));
        assert!(scope.prove(&positive_x).is_none());
        assert!(scope.prove(&positive_y).is_some());

        let mut disjunction = Context::default()
            .assuming_predicate(Predicate::from(positive_x).or(positive_y.clone().into()));
        disjunction.remove_point_facts(Some(&BTreeSet::from([Arc::from("x")])));
        assert!(disjunction.prove(&positive_y).is_none());
    }
}
