//! Checkable judgments about exact symbolic scalars.
//!
//! The checker works on total real-valued terms. Lowering a partially defined
//! expression into the theory therefore requires a separate definedness
//! argument. In particular, machine evaluation and interval estimates are
//! outside this theory.

mod analytic;
mod branch;
mod convergence;
mod decision_cache;
mod diagnostic;
mod disintegration;
mod domain;
pub mod higher_order;
mod implication;
mod interchange_ext;
mod kernel;
mod lemmas;
mod linear;
mod machine;
mod measure;
mod measure_kernel;
mod poly_sign;
mod propositional;
mod rectangle;
mod regularity;
mod series;
mod support;

pub use crate::rules::calculus::SummationCertificate;
pub use crate::rules::calculus::SummationMethod;
pub use crate::rules::calculus::SummationObstructionReason;
pub use crate::rules::poly::groebner_cert::GroebnerCertificate;
pub use crate::rules::poly::groebner_cert::IdealMembershipWitness;
pub use crate::rules::poly::groebner_cert::MonomialOrder;
pub use crate::rules::poly::groebner_cert::NullstellensatzWitness;
pub use crate::rules::poly::groebner_cert::RadicalMembershipWitness;
pub use crate::rules::solve::qe_poly::MPoly;
pub use analytic::ComposedIntegral;
pub use analytic::ComposedInterchange;
pub use analytic::ComposedInterchangeDecision;
pub use analytic::ComposedInterchangeRequirement;
pub use analytic::FixedIntervalDerivative;
pub use analytic::IntegralInterchange;
pub use analytic::IntegralInterchangeDecision;
pub use analytic::InterchangeRequirement;
pub use branch::BranchDecision;
pub use branch::CaseMergeResult;
pub use branch::decide_branch;
pub use branch::lift_piecewise_unary;
pub use branch::refine_for_branch;
pub use branch::try_case_merge;
pub use convergence::AffineNullHyperplane;
pub use convergence::ConvergenceCertificate;
pub use convergence::ConvergenceClaim;
pub use convergence::ConvergenceConclusion;
pub use convergence::ConvergenceDecision;
pub use convergence::ConvergenceMeasure;
pub use convergence::ConvergenceUnknown;
pub use convergence::GeometricFactor;
pub use convergence::JointNullSetCertificate;
pub use convergence::NullChart;
pub use convergence::PiecewiseConvergenceCertificate;
pub use convergence::PiecewiseConvergenceClaim;
pub use convergence::PolynomialChart;
pub(crate) use convergence::bounded_measure_coordinate;
pub(crate) use convergence::polynomial_root_free;
pub use diagnostic::ProofDiagnostic;
pub use disintegration::CellWeight;
pub use disintegration::DisintegratedIntegralCertificate;
pub use disintegration::DisintegratedIntegralClaim;
pub use disintegration::DisintegratedIntegralDecision;
pub use disintegration::DisintegratedIntegralUnknown;
pub use disintegration::DisintegrationCertificate;
pub use disintegration::DisintegrationDecision;
pub use disintegration::DisintegrationUnknown;
pub use disintegration::FiniteJointMeasure;
pub use disintegration::KernelVersion;
pub use disintegration::LabelFiber;
pub use disintegration::LabeledMeasure;
pub use disintegration::ObservationCell;
pub use disintegration::ObservationFiber;
pub use domain::DomainCertificate;
pub use domain::DomainClaim;
pub use domain::DomainUse;
pub use domain::ScalarDomain;
pub use higher_order::SearchResult as HigherOrderSearchResult;
pub use interchange_ext::CustomAxiomRegistry;
pub use interchange_ext::CustomCommutativityAxiom;
pub use interchange_ext::CustomPredicateImplication;
pub use interchange_ext::DominatedConvergenceCertificate;
pub use interchange_ext::ImproperLeibnizCertificate;
pub use interchange_ext::MonotoneConvergenceCertificate;
pub use interchange_ext::OperatorCommutativityCertificate;
pub use interchange_ext::SchwarzSymmetryCertificate;
pub use kernel::FloatTransferWitness;
pub use kernel::Judgment;
pub use kernel::JudgmentClaim;
pub use kernel::JudgmentId;
pub use kernel::ProofTerm;
pub use lemmas::CheckedLemma;
pub use machine::FloatClassTest;
pub use machine::FloatClasses;
pub use measure::IntervalMeasure;
pub use measure::ProductIntegral;
pub use measure::ProductIntegralTheorem;
pub use measure::ProductInterchange;
pub use measure::ProductInterchangeDecision;
pub use measure_kernel::AmbientMeasureIntegral;
pub use measure_kernel::AtomicMass;
pub use measure_kernel::DependentEndpoint;
pub use measure_kernel::DependentInterval;
pub use measure_kernel::MeasureContract;
pub use measure_kernel::MeasureExpr;
pub use measure_kernel::MeasureIntegralCertificate;
pub use measure_kernel::MeasureIntegralClaim;
pub use measure_kernel::MeasureIntegralDecision;
pub use measure_kernel::MeasureIntegralUnknown;
pub use measure_kernel::MeasureRegion;
pub use poly_sign::CadCellWitness;
pub use poly_sign::CadCertificate;
pub use poly_sign::CadCoordinate;
pub use poly_sign::CadDecision;
pub use poly_sign::CadProjectionKind;
pub use poly_sign::CadQuantifier;
pub use poly_sign::CadSamplePoint;
pub use poly_sign::PolySignChecker;
pub use poly_sign::PolySignWitness;
pub use poly_sign::certify_poly_sign;
pub use poly_sign::prove_poly_sign;
pub use poly_sign::prove_sparse_poly_sign;
pub use poly_sign::try_diagonal_sos;
pub(crate) use poly_sign::try_sparse_sos;
pub use propositional::AnalyticPredicate;
pub use propositional::Predicate;
pub use rectangle::RectangularIntegral;
pub use rectangle::RectangularInterchange;
pub use rectangle::RectangularInterchangeDecision;
pub use regularity::AnalyticExpr;
pub use regularity::AnalyticOperator;
pub use regularity::BoxAxis;
pub use regularity::BoxEndpoint;
pub use regularity::Regularity;
pub use regularity::RegularityCertificate;
pub use regularity::RegularityDecision;
pub use regularity::RegularityRequirement;
pub use series::GeometricMajorant;
pub use series::GeometricSeriesIntegral;
pub use series::GeometricSeriesInterchange;
pub use series::GeometricSeriesInterchangeDecision;
pub use series::GeometricSeriesInterchangeRequirement;
pub use series::SeriesIntegral;
pub use series::SeriesInterchange;
pub use series::SeriesInterchangeDecision;
pub use series::SeriesInterchangeRequirement;
pub use support::PremiseOrigin;
pub use support::PremiseUse;
pub use support::ProofSupport;

use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::fmt;
use std::sync::Arc;

use num_rational::BigRational;
use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

/// The coefficient ring of this theory.
pub type Rational = BigRational;

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Atom {
    Symbol(Arc<str>),
    Square(Arc<RealForm>),
}

/// An exact affine combination of real symbols and squares. A square is a
/// nonnegative atom whose identity includes its argument.
#[derive(Clone, Debug, Default, Eq, Ord, PartialEq, PartialOrd)]
pub struct RealForm {
    coefficients: BTreeMap<Atom, Rational>,
    constant: Rational,
}

impl fmt::Display for RealForm {
    fn fmt(
        &self,
        out: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        let mut first = true;
        for (atom, coefficient) in &self.coefficients {
            let negative = coefficient.is_negative();
            if first {
                if negative {
                    out.write_str("-")?;
                }
            } else {
                out.write_str(if negative { " - " } else { " + " })?;
            }
            let magnitude = coefficient.abs();
            if !magnitude.is_one() {
                write!(out, "{magnitude}*")?;
            }
            match atom {
                | Atom::Symbol(name) => {
                    if let Some(coordinate) = name.strip_prefix("\0box") {
                        write!(out, "coordinate[{}]", coordinate.trim_end_matches('\0'))?;
                    } else {
                        out.write_str(name)?;
                    }
                },
                | Atom::Square(argument) => write!(out, "({argument})^2")?,
            }
            first = false;
        }
        if first {
            write!(out, "{}", self.constant)?;
        } else if !self.constant.is_zero() {
            let sign = if self.constant.is_negative() {
                " - "
            } else {
                " + "
            };
            write!(out, "{sign}{}", self.constant.abs())?;
        }
        Ok(())
    }
}

impl RealForm {
    /// A rational literal.
    #[must_use]
    pub fn constant(value: Rational) -> Self {
        Self {
            constant: value,
            ..Self::default()
        }
    }

    pub(crate) fn constant_value(&self) -> Option<&Rational> {
        self.coefficients.is_empty().then_some(&self.constant)
    }

    /// The exact real value of a lexically identified symbol.
    #[must_use]
    pub fn symbol(id: impl Into<Arc<str>>) -> Self {
        Self::atom(Atom::Symbol(id.into()))
    }

    fn atom(atom: Atom) -> Self {
        Self {
            coefficients: BTreeMap::from([(atom, Rational::one())]),
            constant: Rational::zero(),
        }
    }

    /// Add exact forms, combining duplicate coefficients.
    #[must_use]
    #[allow(
        clippy::should_implement_trait,
        reason = "The established exact-form API uses a borrowed right operand and supports method calls without importing Add."
    )]
    pub fn add(
        mut self,
        other: &Self,
    ) -> Self {
        self.add_scaled(other, &Rational::one());
        self
    }

    /// Scale by an exact rational.
    #[must_use]
    pub fn scale(
        mut self,
        factor: &Rational,
    ) -> Self {
        if factor.is_zero() {
            return Self::default();
        }
        self.constant *= factor;
        for value in self.coefficients.values_mut() {
            *value *= factor;
        }
        self
    }

    /// The square of a total real form.
    #[must_use]
    pub fn square(self) -> Self {
        if self.coefficients.is_empty() {
            return Self::constant(&self.constant * &self.constant);
        }
        let first = self.coefficients.values().next().cloned();
        if let Some(first) = first {
            let square_scale = &first * &first;
            let unit = self.scale(&first.recip());
            return Self::atom(Atom::Square(Arc::new(unit))).scale(&square_scale);
        }
        self
    }

    /// Multiply within the supported language of constants and squares.
    #[must_use]
    pub fn multiply(
        self,
        other: Self,
    ) -> Option<Self> {
        if self.coefficients.is_empty() {
            Some(other.scale(&self.constant))
        } else if other.coefficients.is_empty() {
            Some(self.scale(&other.constant))
        } else if self == other {
            Some(self.square())
        } else {
            None
        }
    }

    fn add_scaled(
        &mut self,
        other: &Self,
        factor: &Rational,
    ) {
        if factor.is_zero() {
            return;
        }
        self.constant += &other.constant * factor;
        for (atom, value) in &other.coefficients {
            let sum = self.coefficients.entry(atom.clone()).or_default();
            *sum += value * factor;
            if sum.is_zero() {
                self.coefficients.remove(atom);
            }
        }
    }

    fn collect_symbols(
        &self,
        out: &mut BTreeSet<Arc<str>>,
    ) {
        for atom in self.coefficients.keys() {
            match atom {
                | Atom::Symbol(id) => {
                    out.insert(Arc::clone(id));
                },
                | Atom::Square(argument) => argument.collect_symbols(out),
            }
        }
    }

    fn uses_symbol(
        &self,
        name: &str,
    ) -> bool {
        self.coefficients.keys().any(|atom| {
            match atom {
                | Atom::Symbol(symbol) => symbol.as_ref() == name,
                | Atom::Square(argument) => argument.uses_symbol(name),
            }
        })
    }

    /// Evaluate a form with exact real bindings for every free symbol.
    #[must_use]
    pub fn evaluate(
        &self,
        symbol: &impl Fn(&str) -> Option<Rational>,
    ) -> Option<Rational> {
        let mut result = self.constant.clone();
        for (atom, coefficient) in &self.coefficients {
            let value = match atom {
                | Atom::Symbol(name) => symbol(name)?,
                | Atom::Square(argument) => {
                    let value = argument.evaluate(symbol)?;
                    &value * &value
                },
            };
            result += coefficient * value;
        }
        Some(result)
    }
}

/// A comparison in the exact ordered real theory.
#[derive(
    Clone,
    Copy,
    Debug,
    Eq,
    PartialEq,
    serde::Serialize,
    serde::Deserialize,
    bincode_next::Encode,
    bincode_next::Decode,
)]
pub enum Relation {
    /// Equality.
    Eq,
    /// Disequality.
    Ne,
    /// Strict inequality.
    Lt,
    /// Non-strict inequality.
    Le,
    /// Strict inequality, with the larger term first.
    Gt,
    /// Non-strict inequality, with the larger term first.
    Ge,
}

/// One side of a binary scalar operation.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Operand {
    /// Left operand.
    Left,
    /// Right operand.
    Right,
}

/// On the true edge of an ordered binary64 comparison with either signed
/// zero, identify the operand that cannot be negative or NaN.
///
/// This justifies removing an ordered negative-value check. It conveys no
/// bound on magnitude or finiteness.
#[must_use]
pub const fn nonnegative_on_ordered_float_edge(
    relation: Relation,
    literal_zero: Operand,
) -> Option<Operand> {
    match (relation, literal_zero) {
        | (Relation::Gt | Relation::Ge, Operand::Right) => Some(Operand::Left),
        | (Relation::Lt | Relation::Le, Operand::Left) => Some(Operand::Right),
        | _ => None,
    }
}

/// A relational assumption or goal. Ordered comparisons are oriented so the
/// right-hand side is zero.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Comparison {
    form: RealForm,
    relation: Relation,
}

impl fmt::Display for Comparison {
    fn fmt(
        &self,
        out: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        let symbol = match self.relation {
            | Relation::Eq => "=",
            | Relation::Ne => "≠",
            | Relation::Lt => "<",
            | Relation::Le => "≤",
            | Relation::Gt => ">",
            | Relation::Ge => "≥",
        };
        write!(out, "{} {symbol} 0", self.form)
    }
}

impl Comparison {
    /// Construct a typed comparison.
    #[must_use]
    pub fn new(
        left: RealForm,
        relation: Relation,
        right: &RealForm,
    ) -> Self {
        let mut form = left;
        form.add_scaled(right, &(-Rational::one()));
        let mut relation = relation;
        match relation {
            | Relation::Gt | Relation::Ge => {
                form = form.scale(&(-Rational::one()));
                relation = if relation == Relation::Gt {
                    Relation::Lt
                } else {
                    Relation::Le
                };
            },
            | Relation::Eq | Relation::Ne => {
                if let Some(first) = form.coefficients.values().next().cloned() {
                    form = form.scale(&first.recip());
                }
            },
            | Relation::Lt | Relation::Le => {},
        }
        Self { form, relation }
    }

    /// Logical complement, within the total real theory.
    #[must_use]
    pub fn negate(&self) -> Self {
        let relation = match self.relation {
            | Relation::Eq => Relation::Ne,
            | Relation::Ne => Relation::Eq,
            | Relation::Lt => Relation::Ge,
            | Relation::Le => Relation::Gt,
            | Relation::Gt => Relation::Le,
            | Relation::Ge => Relation::Lt,
        };
        Self::new(self.form.clone(), relation, &RealForm::default())
    }
}

/// Result of a bounded proof search.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum Decision {
    /// The goal is entailed.
    Proven(Certificate),
    /// The complement of the goal is entailed.
    Refuted(Certificate),
    /// The premises entail a contradiction.
    Inconsistent(Certificate),
    /// Search produced no certificate within its fragment and budget.
    Unknown,
}

/// A checked derivation of a premise or of a linear contradiction on each
/// branch. Premises and branches are reconstructed from the judgment.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Certificate(Proof);

#[derive(Clone, Debug, Eq, PartialEq)]
enum Proof {
    Premise(usize),
    LinearContradiction(Vec<Vec<(usize, Rational)>>),
    PropositionalCases(Vec<Certificate>),
    Resolution(Arc<propositional::Refutation>),
    Implications {
        rules: Vec<CustomPredicateImplication>,
        base: Box<Certificate>,
    },
    Weakening {
        premises: Vec<Comparison>,
        proof: Box<Certificate>,
    },
    UsingLemmas {
        lemmas: Vec<Arc<CheckedLemma>>,
        proof: Box<Certificate>,
    },
}

use decision_cache::DecisionCache;

/// A persistent scope with exact scalar and compositional hypotheses.
#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct Context {
    assumptions: Vec<Comparison>,
    predicates: Vec<Predicate>,
    tagged: Vec<support::TaggedPremise>,
    reals: BTreeSet<Arc<str>>,
    real_declarations: BTreeMap<Arc<str>, PremiseOrigin>,
    scalar_domains: BTreeMap<DomainClaim, PremiseOrigin>,
    domain_symbols: BTreeSet<Arc<str>>,
    checked_real_membership: bool,
    analytic_symbols: BTreeSet<Arc<str>>,
    c1_binary: BTreeSet<Arc<str>>,
    continuous_binary: BTreeSet<Arc<str>>,
    geometric_majorants: Vec<GeometricMajorant>,
    learned: Vec<Arc<CheckedLemma>>,
    axioms: Arc<CustomAxiomRegistry>,
    decision_cache: DecisionCache,
}

impl Context {
    /// Register a custom predicate implication `premise => conclusion` in this context.
    #[must_use]
    pub fn with_implication(
        mut self,
        implication: CustomPredicateImplication,
    ) -> Self {
        self.decision_cache.clear();
        let registry = Arc::make_mut(&mut self.axioms);
        if !registry.implications.contains(&implication) {
            registry.implications.push(implication);
        }
        self
    }

    /// Register a custom operator commutativity axiom in this context.
    #[must_use]
    pub fn with_commutativity_axiom(
        mut self,
        axiom: CustomCommutativityAxiom,
    ) -> Self {
        self.decision_cache.clear();
        let registry = Arc::make_mut(&mut self.axioms);
        if let Some(existing) = registry
            .commutativity
            .iter_mut()
            .find(|a| a.name == axiom.name)
        {
            *existing = axiom;
        } else {
            registry.commutativity.push(axiom);
        }
        self
    }

    /// Access the registered custom predicate implications and commutativity axioms.
    #[must_use]
    pub fn axioms(&self) -> &CustomAxiomRegistry {
        &self.axioms
    }

    /// Add a premise to a child scope. The caller owns its provenance.
    #[must_use]
    pub fn assuming(
        mut self,
        premise: Comparison,
    ) -> Self {
        if !self.assumptions.contains(&premise) {
            self.decision_cache.clear();
            premise.form.collect_symbols(&mut self.reals);
            self.assumptions.push(premise);
        }
        self
    }

    /// Add a structured proposition to a child scope. The caller owns its
    /// provenance. Atomic premises keep the fast comparison path.
    #[must_use]
    pub fn assuming_predicate(
        mut self,
        premise: Predicate,
    ) -> Self {
        match premise {
            | Predicate::Truth(true) => self,
            | Predicate::Comparison(comparison) => self.assuming(comparison),
            | premise => {
                if !self.predicates.contains(&premise) {
                    self.decision_cache.clear();
                    premise.visit_atoms(|atom| {
                        match atom {
                            | Predicate::Comparison(comparison) => {
                                comparison.form.collect_symbols(&mut self.reals);
                            },
                            | Predicate::Domain(claim) => {
                                self.checked_real_membership = true;
                                self.domain_symbols.insert(Arc::clone(claim.name()));
                            },
                            | Predicate::Analytic(property) => {
                                self.analytic_symbols.insert(Arc::from(property.function()));
                            },
                            | _ => {},
                        }
                    });
                    self.predicates.push(premise);
                }
                self
            },
        }
    }

    /// Add a scalar premise with the caller's lexical or local identity.
    #[must_use]
    pub fn assuming_from(
        self,
        premise: Comparison,
        origin: PremiseOrigin,
    ) -> Self {
        self.assuming_predicate_from(premise.into(), origin)
    }

    /// Add a structured premise with the caller's lexical or local
    /// identity. Identical judgments at different origins can coexist.
    #[must_use]
    pub fn assuming_predicate_from(
        self,
        premise: Predicate,
        origin: PremiseOrigin,
    ) -> Self {
        if origin == PremiseOrigin::Ambient || premise == Predicate::Truth(true) {
            return self.assuming_predicate(premise);
        }
        let mut context = self.assuming_predicate(premise.clone());
        let tagged = support::TaggedPremise {
            active: premise.clone(),
            source: PremiseUse::new(origin, premise.clone(), premise),
        };
        if !context.tagged.contains(&tagged) {
            context.tagged.push(tagged);
        }
        context
    }

    pub(super) fn premise_use(
        &self,
        active: &Predicate,
    ) -> PremiseUse {
        let matching = || self.tagged.iter().rev().filter(|tag| &tag.active == active);
        matching()
            .find(|tag| matches!(tag.source.origin(), PremiseOrigin::Local(_)))
            .or_else(|| matching().next())
            .map_or_else(
                || PremiseUse::new(PremiseOrigin::Ambient, active.clone(), active.clone()),
                |tag| tag.source.clone(),
            )
    }

    /// Declare that a free symbol ranges over exact real values.
    #[must_use]
    pub fn with_real(
        self,
        symbol: impl Into<Arc<str>>,
    ) -> Self {
        self.with_real_from(symbol, PremiseOrigin::Ambient)
    }

    /// Declare a symbol to be a finite real and keep its declaration's
    /// provenance separate from the truth of scoped comparisons.
    #[must_use]
    pub fn with_real_from(
        mut self,
        symbol: impl Into<Arc<str>>,
        origin: PremiseOrigin,
    ) -> Self {
        let symbol = symbol.into();
        self.decision_cache.clear();
        self.reals.insert(Arc::clone(&symbol));
        self.real_declarations
            .entry(symbol)
            .and_modify(|previous| {
                if matches!(origin, PremiseOrigin::Local(_))
                    || (*previous == PremiseOrigin::Ambient && origin != PremiseOrigin::Ambient)
                {
                    *previous = origin;
                }
            })
            .or_insert(origin);
        self
    }

    /// Origin of an explicit real declaration. A comparison can also
    /// introduce typed reals into the model, so this may return `None`
    /// for a symbol accepted by [`Self::declares_real`].
    #[must_use]
    pub fn real_origin(
        &self,
        symbol: &str,
    ) -> Option<PremiseOrigin> {
        self.real_declarations.get(symbol).copied()
    }

    /// Whether this symbol belongs to the exact-real model.
    #[must_use]
    pub fn declares_real(
        &self,
        symbol: &str,
    ) -> bool {
        if !self.checked_real_membership || self.real_origin(symbol).is_some() {
            return self.reals.contains(symbol);
        }
        // A dormant comparison in a mixed formula cannot supply a type
        // to the active arm. Keep this policy after projecting the scope.
        (self.reals.contains(symbol) || self.mentions_domain(symbol))
            && self
                .prove_domain(&ScalarDomain::Real.claim(symbol))
                .is_some()
    }

    pub(crate) fn mentions_real_form(
        &self,
        symbol: &str,
    ) -> bool {
        self.reals.contains(symbol)
    }

    pub(crate) fn mentions_domain(
        &self,
        symbol: &str,
    ) -> bool {
        self.domain_symbols.contains(symbol)
    }

    pub(crate) fn mentions_symbol(
        &self,
        symbol: &str,
    ) -> bool {
        self.reals.contains(symbol)
            || self.mentions_domain(symbol)
            || self
                .scalar_domains
                .keys()
                .any(|claim| claim.symbol() == symbol)
            || self.c1_binary.contains(symbol)
            || self.continuous_binary.contains(symbol)
            || self.analytic_symbols.contains(symbol)
            || self
                .geometric_majorants
                .iter()
                .any(|majorant| majorant.function() == symbol)
    }

    pub(crate) fn referenced_symbols(&self) -> impl Iterator<Item = &str> {
        self.reals
            .iter()
            .chain(&self.c1_binary)
            .chain(&self.continuous_binary)
            .chain(&self.analytic_symbols)
            .chain(&self.domain_symbols)
            .map(AsRef::as_ref)
            .chain(self.scalar_domains.keys().map(DomainClaim::symbol))
            .chain(
                self.geometric_majorants
                    .iter()
                    .map(GeometricMajorant::function),
            )
    }

    /// Keep hypotheses that hold independently of the coordinates an
    /// operator varies. Domain declarations and global analytic hypotheses
    /// still apply throughout that variation.
    pub(crate) fn remove_point_facts(
        &mut self,
        varying: Option<&BTreeSet<Arc<str>>>,
    ) {
        self.decision_cache.clear();
        let earlier = if varying.is_none_or(|axes| !axes.is_empty()) {
            std::mem::take(&mut self.learned)
        } else {
            Vec::new()
        };
        self.scalar_domains
            .retain(|claim, _| varying.is_some_and(|axes| !axes.contains(claim.name())));
        self.tagged.retain_mut(|tag| {
            let active = match varying {
                | Some(varying) => tag.active.independent_of(varying),
                | None => tag.active.without_point_facts(),
            };
            if active == Predicate::Truth(true) {
                return false;
            }
            tag.source = tag.source.projected(active.clone());
            tag.active = active;
            true
        });
        let Some(varying) = varying else {
            self.assumptions.clear();
            self.predicates = self
                .predicates
                .iter()
                .map(Predicate::without_point_facts)
                .filter(|predicate| *predicate != Predicate::Truth(true))
                .collect();
            self.update_domain_symbols();
            return;
        };
        self.assumptions.retain(|premise| {
            let mut used = BTreeSet::new();
            premise.form.collect_symbols(&mut used);
            used.is_disjoint(varying)
        });
        for predicate in &mut self.predicates {
            *predicate = predicate.independent_of(varying);
        }
        self.predicates
            .retain(|predicate| *predicate != Predicate::Truth(true));
        self.update_domain_symbols();
        if !earlier.is_empty() {
            self.learned = earlier
                .into_iter()
                .filter(|lemma| {
                    let mut inputs = BTreeSet::new();
                    lemma.goal().collect_symbols(&mut inputs);
                    inputs.is_disjoint(varying) && lemma.replay(self).is_some()
                })
                .collect();
        }
    }

    fn update_domain_symbols(&mut self) {
        if self.domain_symbols.is_empty() {
            return;
        }
        self.domain_symbols.clear();
        for predicate in &self.predicates {
            predicate.visit_atoms(|atom| {
                if let Predicate::Domain(claim) = atom {
                    self.domain_symbols.insert(Arc::clone(claim.name()));
                }
            });
        }
    }

    /// Keep point facts that can constrain the free coordinates of a request.
    pub(crate) fn restrict_point_facts_to(
        &mut self,
        free: &BTreeSet<Arc<str>>,
    ) {
        let absent = self
            .reals
            .iter()
            .chain(self.scalar_domains.keys().map(DomainClaim::name))
            .chain(&self.domain_symbols)
            .filter(|name| !free.contains(*name))
            .cloned()
            .collect();
        self.remove_point_facts(Some(&absent));
    }

    /// Include auxiliary coordinates related to the request by a surviving
    /// premise. Independent conjuncts impose separate numeric obligations.
    #[allow(
        clippy::single_call_fn,
        reason = "keeps proof dependencies in the exact-real model"
    )]
    pub(crate) fn extend_point_dependencies(
        &self,
        relevant: &mut BTreeSet<Arc<str>>,
    ) {
        let mut dependencies = Vec::new();
        let mut names = BTreeSet::new();
        for comparison in &self.assumptions {
            comparison.form.collect_symbols(&mut names);
            if !names.is_empty() {
                dependencies.push(std::mem::take(&mut names));
            }
        }
        let mut pending = self
            .predicates
            .iter()
            .map(|premise| (premise, false))
            .collect::<Vec<_>>();
        let mut seen = std::collections::HashSet::new();
        while let Some((premise, negated)) = pending.pop() {
            if !seen.insert((std::ptr::from_ref(premise), negated)) {
                continue;
            }
            match (premise, negated) {
                | (Predicate::Not(inner), _) => pending.push((inner, !negated)),
                | (Predicate::And(left, right), false) | (Predicate::Or(left, right), true) => {
                    pending.extend([(left.as_ref(), negated), (right.as_ref(), negated)]);
                },
                | _ => {
                    premise.collect_symbols(&mut names);
                    if !names.is_empty() {
                        dependencies.push(std::mem::take(&mut names));
                    }
                },
            }
        }
        loop {
            let before = relevant.len();
            dependencies.retain(|symbols| {
                if relevant.is_disjoint(symbols) {
                    true
                } else {
                    relevant.extend(symbols.iter().cloned());
                    false
                }
            });
            if relevant.len() == before {
                break;
            }
        }
    }

    /// Whether the context contains any declarations or assumptions.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.assumptions.is_empty()
            && self.predicates.is_empty()
            && self.reals.is_empty()
            && self.scalar_domains.is_empty()
            && self.c1_binary.is_empty()
            && self.continuous_binary.is_empty()
            && self.geometric_majorants.is_empty()
            && self.learned.is_empty()
            && self.axioms.implications.is_empty()
            && self.axioms.commutativity.is_empty()
    }

    /// Hypotheses, in the order used to check a certificate.
    #[must_use]
    pub fn assumptions(&self) -> &[Comparison] {
        &self.assumptions
    }

    /// Hypotheses involving logical connectives.
    #[must_use]
    pub fn predicates(&self) -> &[Predicate] {
        &self.predicates
    }

    /// Search for a certificate of a judgment or its logical complement.
    #[must_use]
    pub fn decide(
        &self,
        goal: &Comparison,
    ) -> Decision {
        if let Some(proof) = self.contradiction() {
            return Decision::Inconsistent(proof);
        }
        if let Some(proof) = self.prove(goal) {
            return Decision::Proven(proof);
        }
        if !self.axioms.implications.is_empty()
            && let Some(proof) = self.prove_via_implications(&Predicate::Comparison(goal.clone()))
        {
            return Decision::Proven(proof);
        }
        self.prove(&goal.negate())
            .map_or(Decision::Unknown, Decision::Refuted)
    }

    /// Search for a certificate of a structured proposition or its negation.
    #[must_use]
    pub fn decide_predicate(
        &self,
        goal: &Predicate,
    ) -> Decision {
        if let Predicate::Comparison(comparison) = goal {
            return self.decide(comparison);
        }
        if let Some(cached) = self.decision_cache.get(goal) {
            return cached;
        }
        let decision = self.contradiction().map_or_else(
            || {
                self.prove_predicate(goal)
                    .or_else(|| self.prove_via_implications(goal))
                    .map_or_else(
                        || {
                            self.prove_predicate(&goal.negate())
                                .map_or(Decision::Unknown, Decision::Refuted)
                        },
                        Decision::Proven,
                    )
            },
            Decision::Inconsistent,
        );
        self.decision_cache.insert(goal.clone(), decision.clone());
        decision
    }

    /// Search for a proof of the given goal. Search and checking use distinct
    /// code paths, even when both run inside the same process.
    #[must_use]
    pub fn prove(
        &self,
        goal: &Comparison,
    ) -> Option<Certificate> {
        if self.learned.is_empty() {
            return self.search_comparison(goal);
        }
        let proposition = Predicate::Comparison(goal.clone());
        self.recalled(&proposition)
            .or_else(|| self.search_comparison(goal))
            .or_else(|| self.by_lemmas(&proposition))
    }

    fn search_comparison(
        &self,
        goal: &Comparison,
    ) -> Option<Certificate> {
        if let Some(position) = self
            .assumptions
            .iter()
            .position(|hypothesis| hypothesis == goal)
        {
            return Some(Certificate(Proof::Premise(position)));
        }
        let negated = goal.negate();
        let linear = relevant_premises(&self.assumptions, goal).map_or_else(
            || linear::search(&self.assumptions, Some(&negated)),
            |premises| {
                linear::search(&premises, Some(&negated)).map(|proof| {
                    Certificate(Proof::Weakening {
                        premises,
                        proof: Box::new(proof),
                    })
                })
            },
        );
        let proof = linear.or_else(|| {
            if self.predicates.is_empty()
                && !propositional::large_scalar_cover(self, Some(&negated))
            {
                return None;
            }
            propositional::search(self, Some(&Predicate::Comparison(goal.clone())))
        })?;
        self.check(goal, &proof).then_some(proof)
    }

    /// Prove a structured proposition with independently replayable
    /// coverage of all its logical cases.
    #[must_use]
    pub fn prove_predicate(
        &self,
        goal: &Predicate,
    ) -> Option<Certificate> {
        if let Predicate::Comparison(comparison) = goal {
            return self.prove(comparison);
        }
        self.recalled(goal)
            .or_else(|| self.search_proposition(goal))
            .or_else(|| self.by_lemmas(goal))
    }

    fn search_proposition(
        &self,
        goal: &Predicate,
    ) -> Option<Certificate> {
        let proof = propositional::search(self, Some(goal))?;
        self.check_predicate(goal, &proof).then_some(proof)
    }

    /// Replay a proof of a structured proposition against this context.
    #[must_use]
    pub fn check_predicate(
        &self,
        goal: &Predicate,
        proof: &Certificate,
    ) -> bool {
        if let Predicate::Comparison(comparison) = goal {
            return self.check(comparison, proof);
        }
        match &proof.0 {
            | Proof::Implications { rules, base } => {
                self.replay_implications(goal, rules, base).is_some()
            },
            | Proof::Resolution(proof) => proof.replay(self, Some(goal)).is_some(),
            | Proof::PropositionalCases(cases) => propositional::check(self, Some(goal), cases),
            | Proof::UsingLemmas { lemmas, proof } => {
                self.check_lemmas(goal, lemmas, proof).is_some()
            },
            | _ => false,
        }
    }

    /// Search for an explicit contradiction.
    #[must_use]
    pub fn contradiction(&self) -> Option<Certificate> {
        let proof = linear::search(&self.assumptions, None).or_else(|| {
            if self.predicates.is_empty() && !propositional::large_scalar_cover(self, None) {
                return None;
            }
            propositional::search(self, None)
        })?;
        self.check_contradiction(&proof).then_some(proof)
    }

    /// Check evidence of the specified goal in this context.
    #[must_use]
    pub fn check(
        &self,
        goal: &Comparison,
        proof: &Certificate,
    ) -> bool {
        match &proof.0 {
            | Proof::Implications { rules, base } => {
                self.replay_implications(&Predicate::Comparison(goal.clone()), rules, base)
                    .is_some()
            },
            | Proof::Premise(index) => self.assumptions.get(*index) == Some(goal),
            | Proof::LinearContradiction(_) => {
                linear::check(&self.assumptions, Some(&goal.negate()), proof)
            },
            | Proof::Weakening { premises, proof } => {
                premises
                    .iter()
                    .all(|premise| self.assumptions.contains(premise))
                    && linear::check(premises, Some(&goal.negate()), proof)
            },
            | Proof::Resolution(proof) => {
                proof
                    .replay(self, Some(&Predicate::Comparison(goal.clone())))
                    .is_some()
            },
            | Proof::PropositionalCases(cases) => {
                let goal = Predicate::Comparison(goal.clone());
                propositional::check(self, Some(&goal), cases)
            },
            | Proof::UsingLemmas { lemmas, proof } => {
                self.check_lemmas(&Predicate::Comparison(goal.clone()), lemmas, proof)
                    .is_some()
            },
        }
    }

    /// Check evidence that this context has no real model.
    #[must_use]
    pub fn check_contradiction(
        &self,
        proof: &Certificate,
    ) -> bool {
        match &proof.0 {
            | Proof::Resolution(proof) => proof.replay(self, None).is_some(),
            | Proof::PropositionalCases(cases) => propositional::check(self, None, cases),
            | _ => linear::check(&self.assumptions, None, proof),
        }
    }

    /// Replay a scalar proof and recover the checked, sufficient support
    /// for the judgment in the caller's exact-real model.
    #[must_use]
    pub fn check_with_support(
        &self,
        goal: &Comparison,
        proof: &Certificate,
    ) -> Option<ProofSupport> {
        match &proof.0 {
            | Proof::Implications { rules, base } => {
                self.replay_implications(&Predicate::Comparison(goal.clone()), rules, base)
            },
            | Proof::Premise(index) => {
                if self.assumptions.get(*index) != Some(goal) {
                    return None;
                }
                let mut support = ProofSupport::default();
                support.insert(self.premise_use(&goal.clone().into()));
                Some(support)
            },
            | Proof::LinearContradiction(_) => {
                self.linear_support(&self.assumptions, Some(&goal.negate()), proof)
            },
            | Proof::Weakening { premises, proof } => {
                if !premises
                    .iter()
                    .all(|premise| self.assumptions.contains(premise))
                {
                    return None;
                }
                self.linear_support(premises, Some(&goal.negate()), proof)
            },
            | Proof::Resolution(proof) => {
                proof.replay(self, Some(&Predicate::Comparison(goal.clone())))
            },
            | Proof::PropositionalCases(cases) => {
                let goal = Predicate::Comparison(goal.clone());
                propositional::check_with_support(self, Some(&goal), cases)
            },
            | Proof::UsingLemmas { lemmas, proof } => {
                self.check_lemmas(&Predicate::Comparison(goal.clone()), lemmas, proof)
            },
        }
    }

    /// Replay a structured proof and report which signed premises it uses.
    #[must_use]
    pub fn check_predicate_with_support(
        &self,
        goal: &Predicate,
        proof: &Certificate,
    ) -> Option<ProofSupport> {
        if let Predicate::Comparison(comparison) = goal {
            return self.check_with_support(comparison, proof);
        }
        match &proof.0 {
            | Proof::Implications { rules, base } => self.replay_implications(goal, rules, base),
            | Proof::Resolution(proof) => proof.replay(self, Some(goal)),
            | Proof::PropositionalCases(cases) => {
                propositional::check_with_support(self, Some(goal), cases)
            },
            | Proof::UsingLemmas { lemmas, proof } => self.check_lemmas(goal, lemmas, proof),
            | _ => None,
        }
    }

    /// Replay a contradiction and report the support for the conflict.
    #[must_use]
    pub fn check_contradiction_with_support(
        &self,
        proof: &Certificate,
    ) -> Option<ProofSupport> {
        match &proof.0 {
            | Proof::Resolution(proof) => proof.replay(self, None),
            | Proof::PropositionalCases(cases) => {
                propositional::check_with_support(self, None, cases)
            },
            | _ => self.linear_support(&self.assumptions, None, proof),
        }
    }

    fn linear_support(
        &self,
        premises: &[Comparison],
        goal: Option<&Comparison>,
        proof: &Certificate,
    ) -> Option<ProofSupport> {
        let mut support = ProofSupport::default();
        linear::check_with_usage(premises, goal, proof, |index| {
            support.insert(self.premise_use(&premises[index].clone().into()));
        })
        .then_some(support)
    }
}

fn relevant_premises(
    assumptions: &[Comparison],
    goal: &Comparison,
) -> Option<Vec<Comparison>> {
    if assumptions.is_empty() {
        return None;
    }
    let dependencies = assumptions
        .iter()
        .map(|premise| {
            let mut symbols = BTreeSet::new();
            premise.form.collect_symbols(&mut symbols);
            symbols
        })
        .collect::<Vec<_>>();
    let mut relevant = BTreeSet::new();
    goal.form.collect_symbols(&mut relevant);
    let mut included = vec![false; assumptions.len()];
    loop {
        let before = relevant.len();
        for (in_scope, symbols) in included.iter_mut().zip(&dependencies) {
            if !*in_scope && (symbols.is_empty() || !symbols.is_disjoint(&relevant)) {
                *in_scope = true;
                relevant.extend(symbols.iter().cloned());
            }
        }
        if relevant.len() == before {
            break;
        }
    }
    (!included.iter().all(|included| *included)).then(|| {
        assumptions
            .iter()
            .zip(included)
            .filter(|(_, include)| *include)
            .map(|(premise, _)| premise.clone())
            .collect()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn number(n: i64) -> RealForm {
        RealForm::constant(Rational::from_integer(n.into()))
    }

    #[test]
    fn exact_transitivity_replays_only_with_the_required_premises() {
        let x = RealForm::symbol("x#left");
        let y = RealForm::symbol("y");
        let x_over_y = Comparison::new(x.clone(), Relation::Gt, &y);
        let y_over_one = Comparison::new(y, Relation::Ge, &number(1));
        let goal = Comparison::new(x, Relation::Gt, &number(1));
        let context = Context::default()
            .assuming(x_over_y.clone())
            .assuming(y_over_one);
        let proof = context.prove(&goal).expect("strict transitivity");
        assert!(context.check(&goal, &proof));
        assert!(!Context::default().assuming(x_over_y).check(&goal, &proof));
        assert!(!context.check(&goal.negate(), &proof));
        let other_symbol = Comparison::new(RealForm::symbol("x#right"), Relation::Gt, &number(1));
        assert_eq!(context.decide(&other_symbol), Decision::Unknown);
    }

    #[test]
    fn square_and_disequality_check_all_required_cases() {
        let x = RealForm::symbol("x");
        let positive =
            Comparison::new(x.clone().square().add(&number(1)), Relation::Gt, &number(0));
        let nonzero = Comparison::new(x, Relation::Ne, &number(0));
        let context = Context::default();
        assert!(matches!(context.decide(&positive), Decision::Proven(_)));
        assert_eq!(context.decide(&nonzero), Decision::Unknown);
        let impossible = context.assuming(nonzero.clone()).assuming(nonzero.negate());
        let certificate = impossible.contradiction().expect("contradiction");
        assert!(impossible.check_contradiction(&certificate));
        assert!(
            !Context::default()
                .assuming(nonzero)
                .check_contradiction(&certificate)
        );
    }

    #[test]
    fn unrelated_case_splits_do_not_become_proof_dependencies() {
        let context = (0..20).fold(Context::default(), |context, index| {
            let other = RealForm::symbol(format!("other#{index}"));
            context.assuming(Comparison::new(other, Relation::Ne, &number(0)))
        });
        let goal = Comparison::new(
            RealForm::symbol("x").square().add(&number(1)),
            Relation::Gt,
            &number(0),
        );
        let certificate = context.prove(&goal).expect("unconditional positivity");
        assert!(Context::default().check(&goal, &certificate));
    }
}
