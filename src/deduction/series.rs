//! Checked interchange of a series and a definite integral.
//!
//! A geometric majorant independent of the integration coordinate
//! supplies the Weierstrass M-test. Continuity of each term on the finite
//! interval then gives termwise integration, including reversed limits.

use std::collections::BTreeSet;
use std::sync::Arc;

use num_bigint::BigInt;
use num_traits::One;
use num_traits::Signed;

use super::AnalyticExpr;
use super::AnalyticPredicate;
use super::BoxAxis;
use super::BoxEndpoint;
use super::Certificate;
use super::Comparison;
use super::Context;
use super::Predicate;
use super::ProofSupport;
use super::Rational;
use super::RealForm;
use super::Regularity;
use super::RegularityCertificate;
use super::RegularityDecision;
use super::RegularityRequirement;
use super::Relation;
use super::analytic::oriented_boxes;
use super::support::Replay;

/// A declared bound `|f(k, t)| ≤ coefficient * ratio^(k-first)` for every
/// integer `k ≥ first` and every real `t` in the given closed interval.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct GeometricMajorant {
    function: Arc<str>,
    first: BigInt,
    lower: Rational,
    upper: Rational,
    coefficient: Rational,
    ratio: Rational,
}

impl GeometricMajorant {
    /// Validate the shape of the bound before recording the named
    /// hypothesis. A nonzero ratio must be strictly less than one.
    #[must_use]
    pub fn new(
        function: impl Into<Arc<str>>,
        first: impl Into<BigInt>,
        lower: Rational,
        upper: Rational,
        coefficient: Rational,
        ratio: Rational,
    ) -> Option<Self> {
        if lower > upper
            || coefficient.is_negative()
            || ratio.is_negative()
            || ratio >= Rational::one()
        {
            return None;
        }
        Some(Self {
            function: function.into(),
            first: first.into(),
            lower,
            upper,
            coefficient,
            ratio,
        })
    }

    /// The lexical identity of the bounded function.
    #[must_use]
    pub fn function(&self) -> &str {
        &self.function
    }

    /// Function, first index, interval, coefficient, and geometric ratio.
    #[must_use]
    pub fn components(&self) -> (&str, &BigInt, &Rational, &Rational, &Rational, &Rational) {
        (
            &self.function,
            &self.first,
            &self.lower,
            &self.upper,
            &self.coefficient,
            &self.ratio,
        )
    }

    /// Bounds with a later start, smaller interval, larger coefficient and
    /// larger ratio follow from the original pointwise inequality.
    pub(super) fn implies(
        &self,
        other: &Self,
    ) -> bool {
        self.function == other.function
            && self.first <= other.first
            && self.lower <= other.lower
            && self.upper >= other.upper
            && self.coefficient <= other.coefficient
            && self.ratio <= other.ratio
    }

    fn common_bound(
        &self,
        other: &Self,
    ) -> Option<Self> {
        if self.function != other.function {
            return None;
        }
        Self::new(
            Arc::clone(&self.function),
            self.first.clone().max(other.first.clone()),
            self.lower.clone().max(other.lower.clone()),
            self.upper.clone().min(other.upper.clone()),
            self.coefficient.clone().max(other.coefficient.clone()),
            self.ratio.clone().max(other.ratio.clone()),
        )
    }
}

/// A termwise-integration judgment for a series of the form
/// `sum(f(k, t), k, first, +∞)` integrated in `t`.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SeriesIntegral {
    /// The binary integrand, with the series index as its first argument.
    pub function: Arc<str>,
    /// The lexical series index.
    pub index: Arc<str>,
    /// The lexical integration variable.
    pub integration_variable: Arc<str>,
    /// First summation index for this request.
    pub first: BigInt,
    /// Oriented left endpoint.
    pub lower: RealForm,
    /// Oriented right endpoint.
    pub upper: RealForm,
    /// Real declarations used when lowering the endpoints from concrete
    /// syntax, including symbols eliminated by exact arithmetic.
    pub endpoint_symbols: BTreeSet<Arc<str>>,
}

/// A replayable instance of the termwise-integration theorem.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SeriesInterchange {
    claim: SeriesIntegral,
    majorant: GeometricMajorant,
    continuity: Certificate,
    geometric_bound: Certificate,
    endpoint_bounds: [Certificate; 4],
}

impl SeriesInterchange {
    /// The theorem instance checked by this certificate.
    #[must_use]
    pub const fn claim(&self) -> &SeriesIntegral {
        &self.claim
    }
}

/// A prerequisite of the termwise-integration theorem.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum SeriesInterchangeRequirement {
    /// Use distinct names for the integration variable and the index.
    DistinctVariables,
    /// The endpoints must be independent of the index moved outside.
    BoundsIndependentOfIndex,
    /// The terms must be continuous in the integration coordinate.
    ContinuousBinary(Arc<str>),
    /// A named endpoint dependency needs a finite real-domain declaration.
    RealScalar(Arc<str>),
    /// Establish a geometric majorant beginning at or before this index.
    GeometricMajorant {
        /// Identity of the term-generating function.
        function: Arc<str>,
        /// First index in the proposed interchange.
        first: BigInt,
    },
    /// Establish that both oriented endpoints are inside a declared
    /// majorant's interval.
    CoveredInterval,
}

/// The result of checking a proposed termwise integral.
#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(
    clippy::large_enum_variant,
    reason = "Preserve the public termwise integration certificate constructor and pattern matching API."
)]
pub enum SeriesInterchangeDecision {
    /// The request uses a different integrand or binder structure.
    UnsupportedForm,
    /// The request includes an endpoint outside the exact-real language.
    UnsupportedBounds,
    /// The current scope leaves prerequisites outstanding.
    Missing(Vec<SeriesInterchangeRequirement>),
    /// The checked theorem applies in the current scope.
    Proven(SeriesInterchange),
}

/// A series with a geometric factor `q^k` and a possibly index-dependent
/// amplitude. Slots in the amplitude are the index and integration variable.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct GeometricSeriesIntegral {
    /// The term after factoring out `q^k`.
    pub amplitude: Arc<AnalyticExpr>,
    /// An exact ratio independent of the two bound coordinates.
    pub ratio: RealForm,
    /// The first index, including any finite prefix of the series.
    pub first: BigInt,
    /// Oriented left endpoint.
    pub lower: RealForm,
    /// Oriented right endpoint.
    pub upper: RealForm,
    /// Free inputs in the original ratio and endpoint expressions.
    pub outer_symbols: BTreeSet<Arc<str>>,
}

/// A proof of termwise integration from an exact geometric factor and
/// compositional, uniform boundedness of the remaining term.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct GeometricSeriesInterchange {
    claim: GeometricSeriesIntegral,
    ratio: Vec<Certificate>,
    amplitude: [[RegularityCertificate; 2]; 2],
}

impl GeometricSeriesInterchange {
    /// The theorem instance carried by the proof.
    #[must_use]
    pub const fn claim(&self) -> &GeometricSeriesIntegral {
        &self.claim
    }
}

/// A prerequisite for termwise integration with a geometric factor.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum GeometricSeriesInterchangeRequirement {
    /// The ratio or an interval endpoint needs a finite real declaration.
    RealScalar(Arc<str>),
    /// The geometric factor needs absolute ratio below one and requires a
    /// nonzero ratio when a negative power occurs.
    Ratio(Comparison),
    /// The amplitude needs a regularity proof on the full product domain.
    Amplitude(RegularityRequirement),
}

/// Result of looking for a uniform geometric convergence proof.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum GeometricSeriesInterchangeDecision {
    /// The concrete term lacks a recognized geometric factor or binders.
    UnsupportedForm,
    /// A prerequisite encountered in the proof search.
    Missing(GeometricSeriesInterchangeRequirement),
    /// A verified termwise integration theorem.
    Proven(Box<GeometricSeriesInterchange>),
}

impl GeometricSeriesIntegral {
    fn missing_real(
        &self,
        context: &Context,
    ) -> Option<Arc<str>> {
        let mut names = self.outer_symbols.clone();
        self.ratio.collect_symbols(&mut names);
        self.lower.collect_symbols(&mut names);
        self.upper.collect_symbols(&mut names);
        names.into_iter().find(|name| !context.declares_real(name))
    }

    fn ratio_goals(&self) -> Vec<Comparison> {
        let mut goals = vec![
            Comparison::new(
                self.ratio.clone(),
                Relation::Gt,
                &RealForm::constant(-Rational::one()),
            ),
            Comparison::new(
                self.ratio.clone(),
                Relation::Lt,
                &RealForm::constant(Rational::one()),
            ),
        ];
        if self.first.is_negative() {
            goals.push(Comparison::new(
                self.ratio.clone(),
                Relation::Ne,
                &RealForm::default(),
            ));
        }
        goals
    }

    fn boxes(&self) -> [[BoxAxis; 2]; 2] {
        let index = BoxAxis {
            lower: Some(BoxEndpoint::Closed(RealForm::constant(
                Rational::from_integer(self.first.clone()),
            ))),
            upper: None,
        };
        oriented_boxes(&index, &self.lower, &self.upper)
    }
}

const GEOMETRIC_AMPLITUDE_PROPERTIES: [Regularity; 2] =
    [Regularity::Continuous, Regularity::UniformlyBounded];

impl Context {
    /// Prove the geometric ratio bounds, continuity of each term and one
    /// bound on the amplitude over the whole index tail and interval.
    #[must_use]
    pub fn decide_geometric_series_interchange(
        &self,
        claim: GeometricSeriesIntegral,
    ) -> GeometricSeriesInterchangeDecision {
        use GeometricSeriesInterchangeDecision as Decision;
        use GeometricSeriesInterchangeRequirement as Missing;

        if let Some(name) = claim.missing_real(self) {
            return Decision::Missing(Missing::RealScalar(name));
        }
        let mut ratio = Vec::new();
        for goal in claim.ratio_goals() {
            let Some(proof) = self.prove(&goal) else {
                return Decision::Missing(Missing::Ratio(goal));
            };
            ratio.push(proof);
        }
        let prove_box = |axes: [BoxAxis; 2]| {
            let [continuous, bounded] = GEOMETRIC_AMPLITUDE_PROPERTIES.map(|property| {
                self.decide_regularity(Arc::clone(&claim.amplitude), &axes, property)
            });
            match (continuous, bounded) {
                | (RegularityDecision::Proven(continuous), RegularityDecision::Proven(bounded)) => {
                    Ok([continuous, bounded])
                },
                | (RegularityDecision::Missing(requirement), _)
                | (_, RegularityDecision::Missing(requirement)) => Err(requirement),
            }
        };
        let [forward, backward] = claim.boxes().map(prove_box);
        match (forward, backward) {
            | (Ok(forward), Ok(backward)) => {
                Decision::Proven(Box::new(GeometricSeriesInterchange {
                    claim,
                    ratio,
                    amplitude: [forward, backward],
                }))
            },
            | (Err(requirement), _) | (_, Err(requirement)) => {
                Decision::Missing(Missing::Amplitude(requirement))
            },
        }
    }

    /// Verify the geometric convergence instance under the current premises.
    #[must_use]
    pub fn check_geometric_series_interchange(
        &self,
        claim: &GeometricSeriesIntegral,
        proof: &GeometricSeriesInterchange,
    ) -> bool {
        self.check_geometric_series_interchange_using(claim, proof, &mut Replay::Fast)
    }

    /// Replay geometric convergence and termwise integration, with the
    /// external support of the ratio and amplitude proofs.
    #[must_use]
    pub fn check_geometric_series_interchange_with_support(
        &self,
        claim: &GeometricSeriesIntegral,
        proof: &GeometricSeriesInterchange,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| {
            self.check_geometric_series_interchange_using(claim, proof, replay)
        })
    }

    fn check_geometric_series_interchange_using(
        &self,
        claim: &GeometricSeriesIntegral,
        proof: &GeometricSeriesInterchange,
        replay: &mut Replay<'_>,
    ) -> bool {
        let ratio_goals = claim.ratio_goals();
        if &proof.claim != claim
            || claim.missing_real(self).is_some()
            || ratio_goals.len() != proof.ratio.len()
        {
            return false;
        }
        replay.real_inputs(|names| {
            names.extend(claim.outer_symbols.iter().cloned());
            claim.ratio.collect_symbols(names);
            claim.lower.collect_symbols(names);
            claim.upper.collect_symbols(names);
        });
        ratio_goals
            .iter()
            .zip(&proof.ratio)
            .all(|(goal, evidence)| replay.scalar(self, goal, evidence))
            && claim
                .boxes()
                .iter()
                .zip(&proof.amplitude)
                .all(|(axes, evidence)| {
                    GEOMETRIC_AMPLITUDE_PROPERTIES
                        .iter()
                        .zip(evidence)
                        .all(|(&property, proof)| {
                            replay.regularity(self, &claim.amplitude, axes, property, proof)
                        })
                })
    }

    /// Declare a binary real-valued function continuous on all of R².
    #[must_use]
    pub fn with_continuous_binary(
        mut self,
        function: impl Into<Arc<str>>,
    ) -> Self {
        self.decision_cache.clear();
        self.continuous_binary.insert(function.into());
        self
    }

    /// Declare a uniform majorant for the indicated symbolic function.
    /// The caller owns the provenance of the declared inequality.
    #[must_use]
    pub fn with_geometric_majorant(
        mut self,
        majorant: GeometricMajorant,
    ) -> Self {
        if !self.geometric_majorants.contains(&majorant) {
            self.decision_cache.clear();
            self.geometric_majorants.push(majorant);
        }
        self
    }

    /// Check the hypotheses and report any outstanding prerequisites.
    #[must_use]
    pub fn decide_series_interchange(
        &self,
        claim: SeriesIntegral,
    ) -> SeriesInterchangeDecision {
        let mut missing = self.series_requirements(&claim);
        let continuity = self.prove_predicate(&claim.continuity_goal());
        if continuity.is_none() {
            let position = usize::from(claim.index == claim.integration_variable);
            missing.insert(
                position,
                SeriesInterchangeRequirement::ContinuousBinary(Arc::clone(&claim.function)),
            );
        }
        let mut candidates = self.geometric_majorants.clone();
        for premise in &self.predicates {
            premise.visit_atoms(|atom| {
                if let Predicate::Analytic(AnalyticPredicate::GeometricMajorant(majorant)) = atom
                    && !candidates.contains(majorant)
                {
                    candidates.push(majorant.clone());
                }
            });
        }
        candidates.retain(|majorant| {
            majorant.function == claim.function && majorant.first <= claim.first
        });
        // A disjunction can establish a common weaker majorant although it
        // entails neither of the individual bounds. The checker verifies
        // the resulting candidate in every branch.
        if let Some((first, rest)) = candidates.split_first()
            && let Some(common) = rest.iter().try_fold(first.clone(), |accumulated, next| {
                accumulated.common_bound(next)
            })
            && !candidates.contains(&common)
        {
            candidates.push(common);
        }
        let mut candidates = candidates
            .into_iter()
            .filter_map(|majorant| {
                let certificate = self.prove_predicate(&majorant.goal())?;
                Some((majorant, certificate))
            })
            .peekable();
        if candidates.peek().is_none() {
            missing.push(SeriesInterchangeRequirement::GeometricMajorant {
                function: Arc::clone(&claim.function),
                first: claim.first.clone(),
            });
        }
        let Some(continuity) = continuity.filter(|_| missing.is_empty()) else {
            return SeriesInterchangeDecision::Missing(missing);
        };
        for (majorant, geometric_bound) in candidates {
            let Some(endpoint_bounds) = majorant
                .endpoint_goals(&claim)
                .iter()
                .map(|goal| self.prove(goal))
                .collect::<Option<Vec<_>>>()
                .and_then(|bounds| bounds.try_into().ok())
            else {
                continue;
            };
            return SeriesInterchangeDecision::Proven(SeriesInterchange {
                claim,
                majorant,
                continuity,
                geometric_bound,
                endpoint_bounds,
            });
        }
        SeriesInterchangeDecision::Missing(vec![SeriesInterchangeRequirement::CoveredInterval])
    }

    /// Independently replay the interval and theorem hypotheses.
    #[must_use]
    pub fn check_series_interchange(
        &self,
        claim: &SeriesIntegral,
        proof: &SeriesInterchange,
    ) -> bool {
        self.check_series_interchange_using(claim, proof, &mut Replay::Fast)
    }

    /// Replay the declared continuity, majorant and interval coverage of
    /// termwise integration and report their external support.
    #[must_use]
    pub fn check_series_interchange_with_support(
        &self,
        claim: &SeriesIntegral,
        proof: &SeriesInterchange,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_series_interchange_using(claim, proof, replay))
    }

    fn check_series_interchange_using(
        &self,
        claim: &SeriesIntegral,
        proof: &SeriesInterchange,
        replay: &mut Replay<'_>,
    ) -> bool {
        if proof.claim != *claim
            || proof.majorant.function != claim.function
            || proof.majorant.first > claim.first
            || !self.series_requirements(claim).is_empty()
        {
            return false;
        }
        replay.real_inputs(|names| {
            names.extend(claim.endpoint_symbols.iter().cloned());
            claim.lower.collect_symbols(names);
            claim.upper.collect_symbols(names);
        });
        replay.predicate(self, &claim.continuity_goal(), &proof.continuity)
            && replay.predicate(self, &proof.majorant.goal(), &proof.geometric_bound)
            && proof
                .majorant
                .endpoint_goals(claim)
                .iter()
                .zip(&proof.endpoint_bounds)
                .all(|(goal, certificate)| replay.scalar(self, goal, certificate))
    }

    fn series_requirements(
        &self,
        claim: &SeriesIntegral,
    ) -> Vec<SeriesInterchangeRequirement> {
        let mut missing = Vec::new();
        if claim.index == claim.integration_variable {
            missing.push(SeriesInterchangeRequirement::DistinctVariables);
        }
        let mut free = BTreeSet::new();
        claim.lower.collect_symbols(&mut free);
        claim.upper.collect_symbols(&mut free);
        free.extend(claim.endpoint_symbols.iter().cloned());
        if free.contains(&claim.index) {
            missing.push(SeriesInterchangeRequirement::BoundsIndependentOfIndex);
        }
        missing.extend(
            free.into_iter()
                .filter(|name| !self.declares_real(name))
                .map(SeriesInterchangeRequirement::RealScalar),
        );
        missing
    }
}

impl SeriesIntegral {
    fn continuity_goal(&self) -> Predicate {
        Predicate::Analytic(AnalyticPredicate::ContinuousBinary(Arc::clone(
            &self.function,
        )))
    }
}

impl GeometricMajorant {
    fn goal(&self) -> Predicate {
        Predicate::Analytic(AnalyticPredicate::GeometricMajorant(self.clone()))
    }

    fn endpoint_goals(
        &self,
        claim: &SeriesIntegral,
    ) -> [Comparison; 4] {
        let lower = RealForm::constant(self.lower.clone());
        let upper = RealForm::constant(self.upper.clone());
        [
            Comparison::new(lower.clone(), Relation::Le, &claim.lower),
            Comparison::new(claim.lower.clone(), Relation::Le, &upper),
            Comparison::new(lower, Relation::Le, &claim.upper),
            Comparison::new(claim.upper.clone(), Relation::Le, &upper),
        ]
    }
}
