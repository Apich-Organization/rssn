//! Proof of order interchange for products of real intervals equipped with
//! Lebesgue measure or counting measure on the integers.
//!
//! The operators on these domains denote integration in the extended real
//! model. The two certificates use Tonelli and the absolute-integrability
//! form of Fubini, respectively. See Tao, An Introduction to Measure
//! Theory, §1.7.4.

use std::collections::BTreeSet;
use std::sync::Arc;

use super::AnalyticExpr;
use super::AnalyticPredicate;
use super::BoxAxis;
use super::Certificate;
use super::Context;
use super::ConvergenceCertificate;
use super::ConvergenceClaim;
use super::ConvergenceConclusion;
use super::ConvergenceDecision;
use super::ConvergenceMeasure;
use super::Decision as ProofDecision;
use super::Predicate;
use super::ProofSupport;
use super::Regularity;
use super::RegularityCertificate;
use super::RegularityDecision;
use super::RegularityRequirement;
use super::support::Replay;

/// A sigma-finite measure restricted to an interval. An interval whose
/// lower endpoint exceeds its upper endpoint is empty.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum IntervalMeasure {
    /// Lebesgue measure on the interval.
    Lebesgue(BoxAxis),
    /// Counting measure on the integers in the interval.
    Counting(BoxAxis),
}

impl IntervalMeasure {
    pub(crate) const fn axis(&self) -> &BoxAxis {
        match self {
            | Self::Lebesgue(axis) | Self::Counting(axis) => axis,
        }
    }

    const fn finite(&self) -> bool {
        self.axis().lower.is_some() && self.axis().upper.is_some()
    }

    pub(crate) const fn convergence_measure(&self) -> ConvergenceMeasure {
        match self {
            | Self::Lebesgue(_) => ConvergenceMeasure::Lebesgue,
            | Self::Counting(_) => ConvergenceMeasure::Counting,
        }
    }
}

/// A finite product integral. The innermost coordinate occupies slot
/// zero. Subsequent slots record the enclosing coordinates in order.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ProductIntegral {
    /// The jointly measurable expression to check.
    pub integrand: Arc<AnalyticExpr>,
    /// The independent factors of the product measure.
    pub measures: Vec<IntervalMeasure>,
    /// Symbols used in raw endpoints, including those cancelled by the
    /// exact-real lowering of an endpoint.
    pub endpoint_symbols: BTreeSet<Arc<str>>,
}

/// The theorem checked for an order interchange.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ProductIntegralTheorem {
    /// Tonelli, with either a finite integral or positive infinity.
    Tonelli,
    /// Fubini, with a finite integral and absolute integrability.
    Fubini,
}

/// Evidence for the exact expression and the declared product of measures.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ProductInterchange {
    claim: ProductIntegral,
    evidence: Evidence,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Evidence {
    Nonnegative {
        measurable: RegularityCertificate,
        sign: RegularityCertificate,
    },
    BoundedOnFiniteProduct {
        measurable: RegularityCertificate,
        bound: RegularityCertificate,
    },
    AbsolutelyIntegrableBinary(Certificate),
    Convergence(Box<ConvergenceCertificate>),
}

impl ProductInterchange {
    /// The statement on which this certificate was produced.
    #[must_use]
    pub const fn claim(&self) -> &ProductIntegral {
        &self.claim
    }

    /// The theorem and the corresponding interpretation of its conclusion.
    #[must_use]
    pub const fn theorem(&self) -> ProductIntegralTheorem {
        match &self.evidence {
            | Evidence::Nonnegative { .. } => ProductIntegralTheorem::Tonelli,
            | Evidence::BoundedOnFiniteProduct { .. }
            | Evidence::AbsolutelyIntegrableBinary(_)
            | Evidence::Convergence(_) => ProductIntegralTheorem::Fubini,
        }
    }

    /// A replayable absolute bound, including any certified Lebesgue null
    /// fibers. Declaration-based and boundedness proofs have no such witness.
    #[must_use]
    pub fn convergence_certificate(&self) -> Option<&ConvergenceCertificate> {
        match &self.evidence {
            | Evidence::Convergence(proof) => Some(proof),
            | _ => None,
        }
    }
}

/// A proof, a missing premise, or an unsupported surface request.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ProductInterchangeDecision {
    /// The request is outside the repeated product-integral syntax.
    UnsupportedForm,
    /// An interval endpoint could not be represented.
    UnsupportedBounds,
    /// One factor measure depends on the other integration coordinate.
    DependentBounds,
    /// Product measurability or definition of the integrand is unproved.
    MissingMeasurability(RegularityRequirement),
    /// Both nonnegativity and absolute integrability remain unresolved.
    MissingIntegrability {
        /// The unproved prerequisite for Tonelli.
        nonnegative: RegularityRequirement,
        /// When the product has finite measure, the missing boundedness
        /// prerequisite for the current automatic Fubini proof.
        bounded: Option<RegularityRequirement>,
    },
    /// The selected theorem applies to this statement.
    Proven(Box<ProductInterchange>),
}

impl ProductIntegral {
    fn axes(&self) -> Vec<BoxAxis> {
        self.measures
            .iter()
            .map(|measure| measure.axis().clone())
            .collect()
    }

    fn missing_endpoint(
        &self,
        context: &Context,
    ) -> Option<RegularityRequirement> {
        self.endpoint_symbols
            .iter()
            .find(|name| !context.declares_real(name))
            .cloned()
            .map(RegularityRequirement::RealScalar)
    }

    fn convergence_claim(&self) -> ConvergenceClaim {
        ConvergenceClaim {
            expression: Arc::clone(&self.integrand),
            axes: self.axes(),
            measures: self
                .measures
                .iter()
                .map(IntervalMeasure::convergence_measure)
                .collect(),
            geometric_factors: Vec::new(),
            outer_symbols: self.endpoint_symbols.clone(),
        }
    }

    fn absolute_integrability_premise(&self) -> Option<Predicate> {
        let [IntervalMeasure::Lebesgue(_), IntervalMeasure::Lebesgue(_)] = self.measures.as_slice()
        else {
            return None;
        };
        let AnalyticExpr::BinaryFunction(name, [a, b]) = self.integrand.as_ref() else {
            return None;
        };
        match (a.as_ref(), b.as_ref()) {
            | (AnalyticExpr::Coordinate(0), AnalyticExpr::Coordinate(1))
            | (AnalyticExpr::Coordinate(1), AnalyticExpr::Coordinate(0)) => {
                Some(Predicate::Analytic(
                    AnalyticPredicate::AbsolutelyIntegrableBinary(Arc::clone(name)),
                ))
            },
            | _ => None,
        }
    }
}

impl Context {
    /// Derive joint measurability and either absolute integrability or
    /// the nonnegative hypothesis of Tonelli.
    #[must_use]
    pub fn decide_product_interchange(
        &self,
        claim: ProductIntegral,
    ) -> ProductInterchangeDecision {
        use ProductInterchangeDecision as Decision;

        if let Some(reason) = claim.missing_endpoint(self) {
            return Decision::MissingMeasurability(reason);
        }
        if let Some(premise) = claim.absolute_integrability_premise()
            && let ProofDecision::Proven(certificate) = self.decide_predicate(&premise)
        {
            return Decision::Proven(Box::new(ProductInterchange {
                claim,
                evidence: Evidence::AbsolutelyIntegrableBinary(certificate),
            }));
        }
        let unresolved = match self.product_regularity(&claim) {
            | Ok(evidence) => {
                return Decision::Proven(Box::new(ProductInterchange { claim, evidence }));
            },
            | Err(reason) => *reason,
        };
        if let ConvergenceDecision::Proven(proof) =
            self.decide_improper_convergence(claim.convergence_claim())
            && proof.conclusion() == ConvergenceConclusion::Absolute
        {
            return Decision::Proven(Box::new(ProductInterchange {
                claim,
                evidence: Evidence::Convergence(Box::new(proof)),
            }));
        }
        unresolved
    }

    fn product_regularity(
        &self,
        claim: &ProductIntegral,
    ) -> Result<Evidence, Box<ProductInterchangeDecision>> {
        let axes = claim.axes();
        let derive =
            |property| self.decide_regularity(Arc::clone(&claim.integrand), &axes, property);
        let measurable = match derive(Regularity::Measurable) {
            | RegularityDecision::Proven(proof) => proof,
            | RegularityDecision::Missing(reason) => {
                return Err(Box::new(ProductInterchangeDecision::MissingMeasurability(
                    reason,
                )));
            },
        };
        let bounded = if claim.measures.iter().all(IntervalMeasure::finite) {
            match derive(Regularity::UniformlyBounded) {
                | RegularityDecision::Proven(bound) => {
                    return Ok(Evidence::BoundedOnFiniteProduct { measurable, bound });
                },
                | RegularityDecision::Missing(reason) => Some(reason),
            }
        } else {
            None
        };
        match derive(Regularity::Nonnegative) {
            | RegularityDecision::Proven(sign) => Ok(Evidence::Nonnegative { measurable, sign }),
            | RegularityDecision::Missing(nonnegative) => {
                Err(Box::new(ProductInterchangeDecision::MissingIntegrability {
                    nonnegative,
                    bounded,
                }))
            },
        }
    }

    /// Check the theorem's premises without the search or the evaluator.
    #[must_use]
    pub fn check_product_interchange(
        &self,
        claim: &ProductIntegral,
        proof: &ProductInterchange,
    ) -> bool {
        self.check_product_interchange_using(claim, proof, &mut Replay::Fast)
    }

    /// Replay and retain the premises needed by the selected equality.
    #[must_use]
    pub fn check_product_interchange_with_support(
        &self,
        claim: &ProductIntegral,
        proof: &ProductInterchange,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_product_interchange_using(claim, proof, replay))
    }

    fn check_product_interchange_using(
        &self,
        claim: &ProductIntegral,
        proof: &ProductInterchange,
        replay: &mut Replay<'_>,
    ) -> bool {
        if claim != &proof.claim || claim.missing_endpoint(self).is_some() {
            return false;
        }
        let axes = claim.axes();
        replay.real_inputs(|names| names.extend(claim.endpoint_symbols.iter().cloned()));
        let (measurable, property, proof) = match &proof.evidence {
            | Evidence::Nonnegative { measurable, sign } => {
                (measurable, Regularity::Nonnegative, sign)
            },
            | Evidence::BoundedOnFiniteProduct { measurable, bound } => {
                if !claim.measures.iter().all(IntervalMeasure::finite) {
                    return false;
                }
                (measurable, Regularity::UniformlyBounded, bound)
            },
            | Evidence::AbsolutelyIntegrableBinary(proof) => {
                return claim
                    .absolute_integrability_premise()
                    .is_some_and(|premise| replay.predicate(self, &premise, proof));
            },
            | Evidence::Convergence(proof) => {
                return proof.conclusion() == ConvergenceConclusion::Absolute
                    && replay.improper_convergence(self, &claim.convergence_claim(), proof);
            },
        };
        replay.regularity(
            self,
            &claim.integrand,
            &axes,
            Regularity::Measurable,
            measurable,
        ) && replay.regularity(self, &claim.integrand, &axes, property, proof)
    }
}
