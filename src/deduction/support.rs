//! Lexical origins and the support of independently checked judgments.

use std::collections::BTreeSet;
use std::sync::Arc;

use super::AnalyticExpr;
use super::BoxAxis;
use super::Certificate;
use super::Comparison;
use super::Context;
use super::DomainUse;
use super::Predicate;
use super::Regularity;
use super::RegularityCertificate;

/// Identifies the scope that supplied a logical premise. IDs are allocated
/// by the caller and must identify an occurrence in the request's scope.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum PremiseOrigin {
    /// An existing context premise without a caller-supplied identity.
    #[default]
    Ambient,
    /// A caller's lexical assumption, which can escape as a guard.
    Lexical(u64),
    /// A declaration supplied through the legacy scalar facts adapter.
    Legacy(u64),
    /// An assumption introduced inside a proof, such as a case selector.
    Local(u64),
}

/// A checked use of a source premise. The required consequence may be
/// weaker than the source, for example one conjunct of a declared guard.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PremiseUse {
    origin: PremiseOrigin,
    premise: Predicate,
    requirement: Predicate,
}

impl PremiseUse {
    pub(super) const fn new(
        origin: PremiseOrigin,
        premise: Predicate,
        requirement: Predicate,
    ) -> Self {
        Self {
            origin,
            premise,
            requirement,
        }
    }

    /// The caller-supplied identity of the source premise.
    #[must_use]
    pub const fn origin(&self) -> PremiseOrigin {
        self.origin
    }

    /// The full source premise before any projection or weakening.
    #[must_use]
    pub const fn premise(&self) -> &Predicate {
        &self.premise
    }

    /// The part of the premise used by the checked derivation.
    #[must_use]
    pub const fn requirement(&self) -> &Predicate {
        &self.requirement
    }

    pub(super) fn projected(
        &self,
        requirement: Predicate,
    ) -> Self {
        Self::new(self.origin, self.premise.clone(), requirement)
    }
}

/// Sufficient premise uses for a checked proof. The checker can select
/// different sufficient support for another proof of the same judgment.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct ProofSupport {
    uses: Vec<PremiseUse>,
    domain_uses: Vec<DomainUse>,
    required_reals: BTreeSet<Arc<str>>,
}

impl ProofSupport {
    /// The distinct premise uses needed by the checked derivation.
    #[must_use]
    pub fn uses(&self) -> &[PremiseUse] {
        &self.uses
    }

    /// Scalar memberships required by the checked derivation.
    #[must_use]
    pub fn domain_uses(&self) -> &[DomainUse] {
        &self.domain_uses
    }

    /// External symbols which a checked analytic claim requires to range
    /// over finite reals. Bound coordinates and logical guards are separate.
    #[must_use]
    pub const fn required_real_inputs(&self) -> &BTreeSet<Arc<str>> {
        &self.required_reals
    }

    /// Whether the derivation used no user or local assumptions.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.uses.is_empty() && self.domain_uses.is_empty()
    }

    /// Accumulate the support required by two independent subproofs.
    pub fn extend(
        &mut self,
        other: Self,
    ) {
        for used in other.uses {
            self.insert(used);
        }
        for used in other.domain_uses {
            self.insert_domain(used);
        }
        self.required_reals.extend(other.required_reals);
    }

    pub(super) fn insert(
        &mut self,
        used: PremiseUse,
    ) {
        if !self.uses.contains(&used) {
            self.uses.push(used);
        }
    }

    pub(super) fn insert_domain(
        &mut self,
        used: DomainUse,
    ) {
        if !self.domain_uses.contains(&used) {
            self.domain_uses.push(used);
        }
    }

    /// Discharge one verified local assumption. Both its origin and full
    /// source proposition must match, even if its use was projected.
    pub(crate) fn discharge(
        &mut self,
        origin: PremiseOrigin,
        premise: &Predicate,
    ) {
        if matches!(origin, PremiseOrigin::Local(_)) {
            self.uses
                .retain(|used| used.origin() != origin || used.premise() != premise);
        }
    }
}

impl Context {
    /// Check that a proof retains its actual, active sources when its
    /// conclusion is lifted through an operator varying these coordinates.
    pub(crate) fn supports_unvaried(
        &self,
        support: &ProofSupport,
        axes: &BTreeSet<Arc<str>>,
    ) -> bool {
        support.required_real_inputs().is_disjoint(axes)
            && support.domain_uses().iter().all(|used| {
                !axes.contains(used.claim().symbol())
                    && self.use_domain_declaration(used.claim()).as_ref() == Some(used)
            })
            && support
                .uses()
                .iter()
                .all(|used| self.source_is_unvaried(used, axes))
    }

    fn source_is_unvaried(
        &self,
        used: &PremiseUse,
        axes: &BTreeSet<Arc<str>>,
    ) -> bool {
        let requirement = used.requirement();
        let mut names = BTreeSet::new();
        requirement.collect_symbols(&mut names);
        requirement.visit_atoms(|atom| {
            if let Predicate::Analytic(property) = atom {
                names.insert(Arc::from(property.function()));
            }
        });
        if !names.is_disjoint(axes) {
            return false;
        }
        let Some(source) = self.active_source(used) else {
            return false;
        };
        if source == requirement {
            return true;
        }
        Context::default()
            .assuming_predicate(source.independent_of(axes))
            .prove_predicate(requirement)
            .is_some()
    }

    fn active_source<'a>(
        &'a self,
        used: &'a PremiseUse,
    ) -> Option<&'a Predicate> {
        if let Some(tag) = self.tagged.iter().find(|tag| {
            tag.source.origin() == used.origin() && tag.source.premise() == used.premise()
        }) {
            return Some(&tag.active);
        }
        if used.origin() != PremiseOrigin::Ambient {
            return None;
        }
        let premise = used.premise();
        match premise {
            | Predicate::Comparison(comparison) if self.assumptions.contains(comparison) => {
                Some(premise)
            },
            | _ if self.predicates.contains(premise) => Some(premise),
            | Predicate::Analytic(_) => {
                // Direct analytic declarations have an Ambient proof source
                // and do not occur in the proposition list.
                let proof = self.prove_predicate(premise)?;
                let supporting = self.check_predicate_with_support(premise, &proof)?;
                supporting
                    .uses()
                    .iter()
                    .any(|source| {
                        source.origin() == PremiseOrigin::Ambient
                            && source.premise() == premise
                            && source.requirement() == premise
                    })
                    .then_some(premise)
            },
            | _ => None,
        }
    }
}

pub(super) enum Replay<'a> {
    Fast,
    Supporting(&'a mut ProofSupport),
}

impl Replay<'_> {
    pub(super) fn collect(check: impl FnOnce(&mut Replay<'_>) -> bool) -> Option<ProofSupport> {
        let mut support = ProofSupport::default();
        check(&mut Replay::Supporting(&mut support)).then_some(support)
    }

    pub(super) fn subproof(
        &mut self,
        check: impl FnOnce() -> bool,
        trace: impl FnOnce() -> Option<ProofSupport>,
    ) -> bool {
        match self {
            | Self::Fast => check(),
            | Self::Supporting(support) => {
                let Some(traced) = trace() else { return false };
                support.extend(traced);
                true
            },
        }
    }

    pub(super) fn scalar(
        &mut self,
        context: &Context,
        goal: &Comparison,
        evidence: &Certificate,
    ) -> bool {
        self.subproof(
            || context.check(goal, evidence),
            || context.check_with_support(goal, evidence),
        )
    }

    pub(super) fn predicate(
        &mut self,
        context: &Context,
        goal: &Predicate,
        evidence: &Certificate,
    ) -> bool {
        self.subproof(
            || context.check_predicate(goal, evidence),
            || context.check_predicate_with_support(goal, evidence),
        )
    }

    pub(super) fn regularity(
        &mut self,
        context: &Context,
        expression: &AnalyticExpr,
        axes: &[BoxAxis],
        property: Regularity,
        evidence: &RegularityCertificate,
    ) -> bool {
        self.subproof(
            || context.check_regularity(expression, axes, property, evidence),
            || context.check_regularity_with_support(expression, axes, property, evidence),
        )
    }

    pub(super) fn real_inputs(
        &mut self,
        collect: impl FnOnce(&mut BTreeSet<Arc<str>>),
    ) {
        if let Self::Supporting(support) = self {
            collect(&mut support.required_reals);
        }
    }

    pub(super) fn improper_convergence(
        &mut self,
        context: &Context,
        goal: &super::ConvergenceClaim,
        evidence: &super::ConvergenceCertificate,
    ) -> bool {
        self.subproof(
            || context.check_improper_convergence(goal, evidence),
            || context.check_improper_convergence_with_support(goal, evidence),
        )
    }
}

/// The assumption currently derived from a tagged caller premise.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct TaggedPremise {
    pub(super) active: Predicate,
    pub(super) source: PremiseUse,
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::AnalyticPredicate;
    use crate::deduction::Comparison;
    use crate::deduction::Context;
    use crate::deduction::Rational;
    use crate::deduction::RealForm;
    use crate::deduction::Relation;

    fn compare(
        name: &str,
        relation: Relation,
        bound: i32,
    ) -> Comparison {
        Comparison::new(
            RealForm::symbol(name),
            relation,
            &RealForm::constant(Rational::from_integer(bound.into())),
        )
    }

    fn c1(name: &str) -> Predicate {
        Predicate::Analytic(AnalyticPredicate::C1Binary(name.into()))
    }

    fn continuous(name: &str) -> Predicate {
        Predicate::Analytic(AnalyticPredicate::ContinuousBinary(name.into()))
    }

    #[test]
    fn linear_support_counts_used_rows_across_weakening_and_branches() {
        let strong = compare("x", Relation::Ge, 1);
        let weaker = compare("x", Relation::Ge, -1);
        let unrelated = compare("z", Relation::Ge, 0);
        let goal = compare("x", Relation::Ge, 0);
        let context = Context::default()
            .assuming_from(strong.clone(), PremiseOrigin::Lexical(1))
            .assuming_from(weaker, PremiseOrigin::Lexical(2))
            .assuming_from(unrelated, PremiseOrigin::Lexical(3));
        let proof = context.prove(&goal).expect("linear transitivity");
        let required: Predicate = strong.into();
        let support = context
            .check_with_support(&goal, &proof)
            .expect("replayed proof");
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(
                PremiseOrigin::Lexical(1),
                required.clone(),
                required
            )]
        );
        assert!(context.check_with_support(&goal.negate(), &proof).is_none());

        let ne = compare("x", Relation::Ne, 0);
        let hypothesis = Context::default()
            .assuming_from(goal.clone(), PremiseOrigin::Lexical(4))
            .assuming_from(ne.clone(), PremiseOrigin::Lexical(5));
        let positive = compare("x", Relation::Gt, 0);
        let proof = hypothesis.prove(&positive).expect("both disequality cases");
        let support = hypothesis
            .check_with_support(&positive, &proof)
            .expect("replayed proof");
        assert_eq!(support.uses().len(), 2);
        assert!(
            Context::default()
                .assuming(goal)
                .check_with_support(&positive, &proof)
                .is_none()
        );
    }

    #[test]
    fn conjunction_projects_and_negated_disjunction_preserves_polarity() {
        let lower: Predicate = compare("x", Relation::Ge, 1).into();
        let goal: Predicate = compare("x", Relation::Gt, 0).into();
        let contract = lower.clone().and(c1("unrelated"));
        let context =
            Context::default().assuming_predicate_from(contract.clone(), PremiseOrigin::Lexical(7));
        let proof = context
            .prove_predicate(&goal)
            .expect("comparison from conjunction");
        let support = context
            .check_predicate_with_support(&goal, &proof)
            .expect("replayed proof");
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(
                PremiseOrigin::Lexical(7),
                contract,
                lower.clone()
            )]
        );

        let contract = lower.clone().or(c1("unrelated")).negate();
        let context =
            Context::default().assuming_predicate_from(contract.clone(), PremiseOrigin::Lexical(8));
        let negative = lower.negate();
        let proof = context
            .prove_predicate(&negative)
            .expect("negated comparison from negated disjunction");
        let support = context
            .check_predicate_with_support(&negative, &proof)
            .expect("replayed proof");
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(
                PremiseOrigin::Lexical(8),
                contract,
                negative
            )]
        );
    }

    #[test]
    fn a_disjunction_supports_the_result_as_a_formula() {
        let right = compare("x", Relation::Ge, 1);
        let left = compare("x", Relation::Le, -1);
        let disjunction = Predicate::from(right).or(left.into());
        let context = Context::default()
            .assuming_predicate_from(disjunction.clone(), PremiseOrigin::Lexical(9));
        let goal = compare("x", Relation::Ne, 0);
        let proof = context
            .prove(&goal)
            .expect("both sides of the gap exclude zero");
        let support = context
            .check_with_support(&goal, &proof)
            .expect("replayed cases");
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(
                PremiseOrigin::Lexical(9),
                disjunction.clone(),
                disjunction
            )]
        );
    }

    #[test]
    fn analytical_laws_record_the_actual_source_and_signed_case() {
        let fact = c1("f");
        let goal = continuous("f");
        let context = Context::default()
            .assuming_predicate_from(fact.clone(), PremiseOrigin::Lexical(1))
            .assuming_predicate_from(fact.clone(), PremiseOrigin::Local(1));
        let proof = context
            .prove_predicate(&goal)
            .expect("C1 implies continuous");
        let support = context
            .check_predicate_with_support(&goal, &proof)
            .expect("replayed proof");
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(
                PremiseOrigin::Local(1),
                fact.clone(),
                fact.clone()
            )]
        );

        let context = Context::default().with_c1_binary("f");
        let proof = context.prove_predicate(&goal).expect("declared C1");
        let support = context
            .check_predicate_with_support(&goal, &proof)
            .expect("replayed declaration");
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(PremiseOrigin::Ambient, fact.clone(), fact)]
        );
        assert!(
            Context::default()
                .check_predicate_with_support(&goal, &proof)
                .is_none()
        );

        let left = continuous("f");
        let right = continuous("g");
        let disjunction = left.clone().or(right.clone());
        let rejected = right.negate();
        let context = Context::default()
            .assuming_predicate_from(disjunction.clone(), PremiseOrigin::Lexical(2))
            .assuming_predicate_from(rejected.clone(), PremiseOrigin::Local(3));
        let proof = context
            .prove_predicate(&left)
            .expect("the rejected branch closes");
        let support = context
            .check_predicate_with_support(&left, &proof)
            .expect("replayed cases");
        assert!(support.uses().contains(&PremiseUse::new(
            PremiseOrigin::Lexical(2),
            disjunction.clone(),
            disjunction
        )));
        assert!(support.uses().contains(&PremiseUse::new(
            PremiseOrigin::Local(3),
            rejected.clone(),
            rejected
        )));
    }

    #[test]
    fn point_projection_preserves_the_original_lexical_identity() {
        let premise = Predicate::from(compare("x", Relation::Ge, 1)).and(c1("f"));
        let mut context = Context::default()
            .assuming_predicate_from(premise.clone(), PremiseOrigin::Lexical(1))
            .with_real_from("coordinate", PremiseOrigin::Local(2));
        context.remove_point_facts(None);
        let goal = continuous("f");
        let proof = context
            .prove_predicate(&goal)
            .expect("global conjunct survives projection");
        let support = context
            .check_predicate_with_support(&goal, &proof)
            .expect("replayed cases");
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(PremiseOrigin::Lexical(1), premise, c1("f"))]
        );
        assert_eq!(
            context.real_origin("coordinate"),
            Some(PremiseOrigin::Local(2))
        );
    }
}

#[cfg(test)]
mod analytic_tests {
    use super::*;
    use crate::deduction::AnalyticOperator;
    use crate::deduction::AnalyticPredicate;
    use crate::deduction::BoxEndpoint;
    use crate::deduction::ComposedIntegral;
    use crate::deduction::ComposedInterchangeDecision;
    use crate::deduction::FixedIntervalDerivative;
    use crate::deduction::GeometricMajorant;
    use crate::deduction::GeometricSeriesIntegral;
    use crate::deduction::GeometricSeriesInterchangeDecision;
    use crate::deduction::Rational;
    use crate::deduction::RealForm;
    use crate::deduction::RectangularIntegral;
    use crate::deduction::RectangularInterchangeDecision;
    use crate::deduction::RegularityDecision;
    use crate::deduction::Relation;
    use crate::deduction::SeriesIntegral;
    use crate::deduction::SeriesInterchangeDecision;

    fn real(value: i32) -> RealForm {
        RealForm::constant(Rational::from_integer(value.into()))
    }

    fn names<const N: usize>(names: [&str; N]) -> BTreeSet<Arc<str>> {
        names.into_iter().map(Arc::from).collect()
    }

    fn positive(name: &str) -> Comparison {
        Comparison::new(RealForm::symbol(name), Relation::Gt, &real(0))
    }

    fn c1(name: &str) -> Predicate {
        Predicate::Analytic(AnalyticPredicate::C1Binary(name.into()))
    }

    fn log_of_sum(children: Vec<AnalyticExpr>) -> Arc<AnalyticExpr> {
        let sum = AnalyticExpr::Primitive(
            AnalyticOperator::Add,
            children.into_iter().map(Arc::new).collect(),
        );
        Arc::new(AnalyticExpr::Primitive(
            AnalyticOperator::Log,
            vec![Arc::new(sum)],
        ))
    }

    fn assert_single(
        support: &ProofSupport,
        origin: PremiseOrigin,
        required: Predicate,
    ) {
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(origin, required.clone(), required)]
        );
    }

    #[test]
    fn discharge_matches_the_full_premise_as_well_as_its_local_identity() {
        let p = c1("f");
        let q = c1("g");
        let local = PremiseOrigin::Local(0);
        let mut support = ProofSupport::default();
        support.insert(PremiseUse::new(
            PremiseOrigin::Lexical(0),
            p.clone(),
            p.clone(),
        ));
        support.insert(PremiseUse::new(local, q.clone(), q.clone()));
        let source = p.clone().and(q.clone());
        support.insert(PremiseUse::new(local, source.clone(), p.clone()));
        support.discharge(local, &p);
        assert_eq!(support.uses().len(), 3);
        support.discharge(local, &source);
        assert_eq!(support.uses().len(), 2);
    }

    #[test]
    fn box_bounds_are_discharged_without_discharging_the_parent_case() {
        let prior = PremiseOrigin::Local(0);
        let offset = positive("offset");
        let context = Context::default().assuming_from(offset.clone(), prior);
        let integrand = log_of_sum(vec![
            AnalyticExpr::Coordinate(0),
            AnalyticExpr::Free("offset".into()),
        ]);
        let axes = [BoxAxis {
            lower: Some(BoxEndpoint::Closed(real(0))),
            upper: None,
        }];
        let RegularityDecision::Proven(proof) =
            context.decide_regularity(Arc::clone(&integrand), &axes, Regularity::C1)
        else {
            panic!("the parent case and the box bound establish positivity together");
        };
        let support = context
            .check_regularity_with_support(&integrand, &axes, Regularity::C1, &proof)
            .expect("replayed regularity");
        assert_eq!(support.required_real_inputs(), &names(["offset"]));
        assert_single(&support, prior, offset.into());
    }

    #[test]
    fn both_differentiation_theorems_report_external_support() {
        let contract = c1("f").and(c1("unrelated"));
        let context = Context::default()
            .with_real("x")
            .with_real("a")
            .with_real("erased")
            .assuming_predicate_from(contract.clone(), PremiseOrigin::Lexical(3));
        let claim = FixedIntervalDerivative {
            function: "f".into(),
            parameter: "x".into(),
            integration_variable: "t".into(),
            lower: RealForm::symbol("a"),
            upper: real(1),
            endpoint_symbols: names(["erased"]),
        };
        let proof = context.prove_integral_interchange(&claim).expect("f is C1");
        let support = context
            .check_integral_interchange_with_support(&claim, &proof)
            .expect("replayed hypotheses");
        assert_eq!(support.required_real_inputs(), &names(["x", "a", "erased"]));
        assert_eq!(
            support.uses(),
            &[PremiseUse::new(
                PremiseOrigin::Lexical(3),
                contract,
                c1("f")
            )]
        );

        let prior = PremiseOrigin::Local(0);
        let anchor = positive("x");
        let context = Context::default()
            .with_real("erased")
            .assuming_from(anchor.clone(), prior);
        let claim = ComposedIntegral {
            integrand: log_of_sum(vec![
                AnalyticExpr::Coordinate(0),
                AnalyticExpr::Coordinate(1),
            ]),
            parameter: "x".into(),
            lower: real(0),
            upper: real(1),
            endpoint_symbols: names(["erased"]),
        };
        let ComposedInterchangeDecision::Proven(proof) =
            context.decide_composed_interchange(claim.clone())
        else {
            panic!("x is in an open positive neighborhood");
        };
        let support = context
            .check_composed_interchange_with_support(&claim, &proof)
            .expect("replayed open neighborhood and product box");
        assert_eq!(support.required_real_inputs(), &names(["x", "erased"]));
        assert_single(&support, prior, anchor.into());
    }

    #[test]
    fn both_series_theorems_retain_their_rate_dependencies() {
        let majorant = |coefficient: i32, numerator: i32, denominator: i32| {
            let bound = GeometricMajorant::new(
                "f",
                0,
                Rational::default(),
                Rational::from_integer(1.into()),
                Rational::from_integer(coefficient.into()),
                Rational::new(numerator.into(), denominator.into()),
            )
            .expect("valid majorant");
            Predicate::Analytic(AnalyticPredicate::GeometricMajorant(bound))
        };
        let either_rate = majorant(1, 3, 4).or(majorant(2, 1, 2));
        let context = Context::default()
            .with_real("erased")
            .assuming_predicate_from(c1("f"), PremiseOrigin::Lexical(1))
            .assuming_predicate_from(either_rate.clone(), PremiseOrigin::Lexical(2));
        let claim = SeriesIntegral {
            function: "f".into(),
            index: "k".into(),
            integration_variable: "t".into(),
            first: 0.into(),
            lower: real(1),
            upper: real(0),
            endpoint_symbols: names(["erased"]),
        };
        let SeriesInterchangeDecision::Proven(proof) =
            context.decide_series_interchange(claim.clone())
        else {
            panic!("both alternatives admit a common geometric majorant");
        };
        let support = context
            .check_series_interchange_with_support(&claim, &proof)
            .expect("replayed continuity and common majorant");
        assert_eq!(support.required_real_inputs(), &names(["erased"]));
        assert_eq!(support.uses().len(), 2);
        assert!(support.uses().contains(&PremiseUse::new(
            PremiseOrigin::Lexical(2),
            either_rate.clone(),
            either_rate
        )));

        let prior = PremiseOrigin::Local(0);
        let ratio = Comparison::new(
            RealForm::symbol("q"),
            Relation::Eq,
            &RealForm::constant(Rational::new((-1).into(), 2.into())),
        );
        let context = Context::default()
            .with_real("erased")
            .assuming_from(ratio.clone(), prior);
        let claim = GeometricSeriesIntegral {
            amplitude: log_of_sum(vec![
                AnalyticExpr::Coordinate(1),
                AnalyticExpr::Rational(Rational::from_integer(2.into())),
            ]),
            ratio: RealForm::symbol("q"),
            first: (-1).into(),
            lower: real(0),
            upper: real(1),
            outer_symbols: names(["erased"]),
        };
        let GeometricSeriesInterchangeDecision::Proven(proof) =
            context.decide_geometric_series_interchange(claim.clone())
        else {
            panic!("the nonzero ratio is absolutely below one, with a bounded amplitude");
        };
        let support = context
            .check_geometric_series_interchange_with_support(&claim, &proof)
            .expect("replayed ratio and bounded amplitude");
        assert_eq!(support.required_real_inputs(), &names(["q", "erased"]));
        assert_single(&support, prior, ratio.into());
    }

    #[test]
    fn rectangular_interchange_reports_free_inputs_without_box_premises() {
        let prior = PremiseOrigin::Local(0);
        let offset = positive("offset");
        let context = Context::default()
            .with_real("erased")
            .assuming_from(offset.clone(), prior);
        let claim = RectangularIntegral {
            integrand: log_of_sum(vec![
                AnalyticExpr::Coordinate(0),
                AnalyticExpr::Coordinate(1),
                AnalyticExpr::Free("offset".into()),
            ]),
            bounds: [[real(0), real(1)], [real(1), real(0)]],
            endpoint_symbols: names(["erased"]),
        };
        let RectangularInterchangeDecision::Proven(proof) =
            context.decide_rectangular_interchange(claim.clone())
        else {
            panic!("the oriented rectangle stays within the logarithm's domain");
        };
        let support = context
            .check_rectangular_interchange_with_support(&claim, &proof)
            .expect("replayed continuity on the rectangle");
        assert_eq!(support.required_real_inputs(), &names(["offset", "erased"]));
        assert_single(&support, prior, offset.into());
    }
}

#[cfg(test)]
mod unvaried_tests {
    use super::*;
    use crate::deduction::RealForm;
    use crate::deduction::Relation;

    #[test]
    fn lifting_rechecks_the_projected_source_and_its_identity() {
        let external: Predicate =
            Comparison::new(RealForm::symbol("a"), Relation::Eq, &RealForm::default()).into();
        let point: Predicate =
            Comparison::new(RealForm::symbol("x"), Relation::Gt, &RealForm::default()).into();
        let both = external.clone().and(point.clone());
        let either = external.clone().or(point);
        let origin = PremiseOrigin::Lexical(3);
        let axes = BTreeSet::from([Arc::from("x")]);
        let context = Context::default().assuming_predicate_from(both.clone(), origin);
        let mut support = ProofSupport::default();
        support.insert(PremiseUse::new(origin, both.clone(), external.clone()));
        assert!(context.supports_unvaried(&support, &axes));
        let wrong_origin =
            Context::default().assuming_predicate_from(both, PremiseOrigin::Lexical(4));
        assert!(!wrong_origin.supports_unvaried(&support, &axes));
        let mut false_projection = ProofSupport::default();
        false_projection.insert(PremiseUse::new(origin, either.clone(), external));
        assert!(
            !Context::default()
                .assuming_predicate_from(either, origin)
                .supports_unvaried(&false_projection, &axes)
        );
    }
}
