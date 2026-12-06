//! Positive Borel product measures, exact region restrictions and checked
//! hypotheses for Tonelli or absolute-integrability Fubini.

mod contract;
mod region;
#[cfg(test)]
mod tests;

pub use contract::MeasureContract;
pub use region::DependentEndpoint;
pub use region::DependentInterval;
pub use region::MeasureRegion;

use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::Signed;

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
use super::Decision;
use super::PolynomialChart;
use super::Predicate;
use super::ProductIntegralTheorem;
use super::ProofSupport;
use super::Rational;
use super::Regularity;
use super::RegularityCertificate;
use super::RegularityDecision;
use super::convergence::RestrictedChartCertificate;
use super::regularity::CoordinateComparison;
use super::support::Replay;
use region::RegionProof;

const MAX_COORDINATES: usize = 4;
const MAX_MEASURE_NODES: usize = 64;
const MAX_REGION_NODES: usize = 192;

/// One exact atom of a finite positive Borel measure.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct AtomicMass {
    /// Real support point.
    pub point: Rational,
    /// Nonnegative exact mass. Duplicate locations add their masses.
    pub weight: Rational,
}

/// Composable real Borel measure expressions, with local coordinate slots
/// on restricted product subtrees.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MeasureExpr {
    /// Lebesgue measure on the real line.
    Lebesgue,
    /// Counting measure supported on the integers.
    CountingIntegers,
    /// Exact finite positive atomic measure, including noninteger atoms.
    FiniteAtomic(Vec<AtomicMass>),
    /// A named measure whose required properties are lexical premises.
    Declared(Arc<str>),
    /// Ordered product of independent factors.
    Product(Vec<Self>),
    /// Restrict the base measure to a Borel region, using its local slots.
    Restrict {
        /// Base measure expression.
        base: Box<Self>,
        /// Restricting indicator region.
        region: MeasureRegion,
    },
    /// Weighted positive measure on the ambient product. The density must
    /// be proved finite, Borel measurable and nonnegative there.
    Weighted {
        /// Base measure expression.
        base: Box<Self>,
        /// Density using the local slots of the base measure.
        density: Arc<AnalyticExpr>,
    },
}

/// A measure integral over an ambient product box with optional further
/// restrictions. The default extension outside the restricting region is
/// exactly zero, without evaluating the integrand there.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MeasureIntegralClaim {
    /// Measure expression, with the innermost measure in slot zero.
    pub measure: MeasureExpr,
    /// Independent ambient restrictions, in flattened coordinate order.
    pub ambient: Vec<BoxAxis>,
    /// Concrete function on the measured region.
    pub integrand: Arc<AnalyticExpr>,
    /// Finite outer symbols retained from the source lowering.
    pub outer_symbols: BTreeSet<Arc<str>>,
}

/// Independent factors and the guarded integrand on the flattened
/// ambient product. The indicator governs where the integrand is used.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct AmbientMeasureIntegral {
    /// Independent factors, with any weights moved into the integrand.
    pub factors: Vec<MeasureExpr>,
    /// The rebased intersection of all restrictions.
    pub indicator: MeasureRegion,
    /// The original integrand, multiplied by all rebased densities.
    pub integrand: Arc<AnalyticExpr>,
}

impl MeasureIntegralClaim {
    /// Flatten the independent ambient factors and rebase every nested
    /// restriction to a single product indicator in the original slot order.
    /// Consumers zero-extend the integrand outside this region.
    #[must_use]
    pub fn ambient_product_and_indicator(&self) -> Option<(Vec<MeasureExpr>, MeasureRegion)> {
        let plan = measure_plan(self)?;
        if !plan.densities.is_empty() {
            return None;
        }
        let factors = plan.leaves.into_iter().cloned().collect();
        Some((factors, MeasureRegion::And(plan.regions)))
    }

    /// Flatten a restricted or weighted measure without losing the source
    /// densities. The result is a structural lowering, to be used with a
    /// checked measure integral before interchanging integration order.
    #[must_use]
    pub fn ambient_integral(&self) -> Option<AmbientMeasureIntegral> {
        let plan = measure_plan(self)?;
        let integrand = plan.integrand(self);
        Some(AmbientMeasureIntegral {
            factors: plan.leaves.into_iter().cloned().collect(),
            indicator: MeasureRegion::And(plan.regions),
            integrand,
        })
    }
}

/// Missing premise of the checked measure-integral theorem.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MeasureIntegralUnknown {
    /// The measure syntax, coordinates or ambient box are invalid or unsupported.
    UnsupportedForm,
    /// No checked sigma-finite contract applies to this named measure.
    SigmaFinite(Arc<str>),
    /// An outer source value has no finite real interpretation.
    RealScalar(Arc<str>),
    /// The indicator region is not proved Borel in the ambient box.
    RegionMeasurability,
    /// Joint measurability and the requested sign or absolute estimate are unresolved.
    Integrability,
}

/// A checked interchange theorem or the unresolved mathematical premise.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum MeasureIntegralDecision {
    /// A replayable witness for applying the stated interchange theorem.
    Proven(Box<MeasureIntegralCertificate>),
    /// The checked rules leave the request unresolved.
    Unknown(MeasureIntegralUnknown),
}

/// A measure, region and analytic judgment tied to one concrete claim.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MeasureIntegralCertificate {
    claim: MeasureIntegralClaim,
    measure: Vec<Option<ContractProof>>,
    region: RegionProof,
    densities: Vec<DensityProof>,
    evidence: IntegralEvidence,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct DensityProof {
    measurable: RegularityCertificate,
    nonnegative: RegularityCertificate,
}

impl DensityProof {
    fn derive(
        context: &Context,
        source: &Arc<AnalyticExpr>,
        axes: &[BoxAxis],
    ) -> Option<Self> {
        let prove = |property| {
            match context.decide_regularity(Arc::clone(source), axes, property) {
                | RegularityDecision::Proven(certificate) => Some(certificate),
                | RegularityDecision::Missing(_) => None,
            }
        };
        Some(Self {
            measurable: prove(Regularity::Measurable)?,
            nonnegative: prove(Regularity::Nonnegative)?,
        })
    }

    fn check(
        &self,
        context: &Context,
        source: &AnalyticExpr,
        axes: &[BoxAxis],
        replay: &mut Replay<'_>,
    ) -> bool {
        replay.regularity(
            context,
            source,
            axes,
            Regularity::Measurable,
            &self.measurable,
        ) && replay.regularity(
            context,
            source,
            axes,
            Regularity::Nonnegative,
            &self.nonnegative,
        )
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum IntegralEvidence {
    Nonnegative {
        measurable: RegularityCertificate,
        sign: RegularityCertificate,
    },
    Bounded {
        measurable: RegularityCertificate,
        bound: RegularityCertificate,
        finite: Vec<FiniteMeasure>,
    },
    Dominated {
        measures: Vec<Option<ContractProof>>,
        convergence: AbsoluteProductProof,
    },
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum AbsoluteProductProof {
    Ambient(Box<ConvergenceCertificate>),
    Restricted(Box<RestrictedChartCertificate>),
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum FiniteMeasure {
    FiniteInterval,
    FiniteAtomic,
    Contract(ContractProof),
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct ContractProof {
    requirement: MeasureContract,
    certificate: Certificate,
}

impl ContractProof {
    fn derive(
        context: &Context,
        requirement: MeasureContract,
    ) -> Option<Self> {
        if !requirement.valid() {
            return None;
        }
        let predicate = Predicate::Analytic(AnalyticPredicate::Measure(requirement.clone()));
        let Decision::Proven(certificate) = context.decide_predicate(&predicate) else {
            return None;
        };
        Some(Self {
            requirement,
            certificate,
        })
    }

    fn check(
        &self,
        context: &Context,
        replay: &mut Replay<'_>,
    ) -> bool {
        self.requirement.valid()
            && replay.predicate(
                context,
                &Predicate::Analytic(AnalyticPredicate::Measure(self.requirement.clone())),
                &self.certificate,
            )
    }
}

impl MeasureIntegralCertificate {
    /// Exact measure and expression bound to this proof.
    #[must_use]
    pub const fn claim(&self) -> &MeasureIntegralClaim {
        &self.claim
    }

    /// The theorem whose premises the certificate checks.
    #[must_use]
    pub const fn theorem(&self) -> ProductIntegralTheorem {
        match self.evidence {
            | IntegralEvidence::Nonnegative { .. } => ProductIntegralTheorem::Tonelli,
            | IntegralEvidence::Bounded { .. } | IntegralEvidence::Dominated { .. } => {
                ProductIntegralTheorem::Fubini
            },
        }
    }

    /// The absolute convergence witness if it covers the full ambient product.
    #[must_use]
    pub fn convergence_certificate(&self) -> Option<&ConvergenceCertificate> {
        match &self.evidence {
            | IntegralEvidence::Dominated {
                convergence: AbsoluteProductProof::Ambient(convergence),
                ..
            } => Some(convergence),
            | _ => None,
        }
    }

    /// Replayed local polynomial charts used by the product comparison.
    /// A restricted product may exclude boxes proved outside its indicator.
    #[must_use]
    pub fn polynomial_charts(&self) -> Vec<&PolynomialChart> {
        match &self.evidence {
            | IntegralEvidence::Dominated { convergence, .. } => {
                match convergence {
                    | AbsoluteProductProof::Ambient(proof) => proof.polynomial_charts(),
                    | AbsoluteProductProof::Restricted(proof) => proof.polynomial_charts(),
                }
            },
            | _ => Vec::new(),
        }
    }

    /// Exact rational upper bound on the absolute integral when every
    /// comparison supplied numeric bounds. Restrictions can only reduce it.
    #[must_use]
    pub fn quantitative_bound(&self) -> Option<Rational> {
        self.comparison_bound(None)
    }

    /// Bound the absolute measured integral in the certified local tube
    /// union when a numerical chart comparison is available.
    #[must_use]
    pub fn joint_null_tube_bound(
        &self,
        radius: &Rational,
    ) -> Option<Rational> {
        self.comparison_bound(Some(radius))
    }

    fn comparison_bound(
        &self,
        radius: Option<&Rational>,
    ) -> Option<Rational> {
        let IntegralEvidence::Dominated {
            measures,
            convergence,
        } = &self.evidence
        else {
            return None;
        };
        let mut bound = match (convergence, radius) {
            | (AbsoluteProductProof::Ambient(proof), None) => proof.quantitative_bound(),
            | (AbsoluteProductProof::Restricted(proof), None) => proof.quantitative_bound(),
            | (AbsoluteProductProof::Ambient(proof), Some(radius)) => {
                proof.joint_null_tube_bound(radius)
            },
            | (AbsoluteProductProof::Restricted(proof), Some(radius)) => {
                proof.joint_null_tube_bound(radius)
            },
        }?;
        for proof in measures.iter().flatten() {
            let MeasureContract::LebesgueDominated { density, .. } = &proof.requirement else {
                return None;
            };
            bound *= density;
        }
        Some(bound)
    }
}

struct MeasurePlan<'a> {
    leaves: Vec<&'a MeasureExpr>,
    regions: Vec<MeasureRegion>,
    densities: Vec<Arc<AnalyticExpr>>,
}

impl MeasurePlan<'_> {
    fn integrand(
        &self,
        claim: &MeasureIntegralClaim,
    ) -> Arc<AnalyticExpr> {
        if self.densities.is_empty() {
            return Arc::clone(&claim.integrand);
        }
        let mut factors = vec![Arc::clone(&claim.integrand)];
        factors.extend(self.densities.iter().cloned());
        Arc::new(AnalyticExpr::Primitive(
            super::AnalyticOperator::Multiply,
            factors,
        ))
    }

    fn conjunctive_constraints(&self) -> Vec<CoordinateComparison> {
        let mut result = Vec::new();
        for region in &self.regions {
            region.conjunction_constraints(&mut result);
        }
        result
    }
}

fn measure_plan(claim: &MeasureIntegralClaim) -> Option<MeasurePlan<'_>> {
    fn visit<'a>(
        measure: &'a MeasureExpr,
        depth: usize,
        fuel: &mut usize,
        region_fuel: &mut usize,
        output: &mut MeasurePlan<'a>,
    ) -> Option<()> {
        *fuel = fuel.checked_sub(1)?;
        if depth > MAX_MEASURE_NODES || output.leaves.len() > MAX_COORDINATES {
            return None;
        }
        match measure {
            | MeasureExpr::Product(factors) => {
                if factors.is_empty() {
                    return None;
                }
                for factor in factors {
                    visit(factor, depth + 1, fuel, region_fuel, output)?;
                }
            },
            | MeasureExpr::Restrict { base, region } => {
                let offset = output.leaves.len();
                visit(base, depth + 1, fuel, region_fuel, output)?;
                let n = output.leaves.len().checked_sub(offset)?;
                output.regions.push(region.rebase(offset, n, region_fuel)?);
            },
            | MeasureExpr::Weighted { base, density } => {
                let offset = output.leaves.len();
                visit(base, depth + 1, fuel, region_fuel, output)?;
                let n = output.leaves.len().checked_sub(offset)?;
                output
                    .densities
                    .push(region::rebase_expression(density, offset, n, region_fuel)?);
            },
            | MeasureExpr::FiniteAtomic(atoms) => {
                if atoms.len() > 4096
                    || atoms.iter().any(|a| {
                        a.point.denom() <= &0.into()
                            || a.weight.denom() <= &0.into()
                            || a.weight.is_negative()
                    })
                {
                    return None;
                }
                output.leaves.push(measure);
            },
            | MeasureExpr::Lebesgue | MeasureExpr::CountingIntegers | MeasureExpr::Declared(_) => {
                output.leaves.push(measure)
            },
        }
        Some(())
    }
    let mut plan = MeasurePlan {
        leaves: Vec::new(),
        regions: Vec::new(),
        densities: Vec::new(),
    };
    let mut measure_fuel = MAX_MEASURE_NODES;
    let mut region_fuel = MAX_REGION_NODES;
    visit(
        &claim.measure,
        0,
        &mut measure_fuel,
        &mut region_fuel,
        &mut plan,
    )?;
    let n = plan.leaves.len();
    if n == 0 || n > MAX_COORDINATES || n != claim.ambient.len() {
        return None;
    }
    region::visit_coordinates(&claim.integrand, &mut region_fuel, 0, &mut |slot| {
        (slot < n).then_some(())
    })?;
    Some(plan)
}

impl Context {
    /// Search for checked absolute integrability or a nonnegative integrand.
    #[must_use]
    pub fn decide_measure_integral(
        &self,
        claim: MeasureIntegralClaim,
    ) -> MeasureIntegralDecision {
        self.decide_measure_integral_using(claim, None)
    }

    /// Search for the explicitly selected Tonelli or Fubini theorem.
    #[must_use]
    pub fn decide_measure_integral_for(
        &self,
        claim: MeasureIntegralClaim,
        theorem: ProductIntegralTheorem,
    ) -> MeasureIntegralDecision {
        self.decide_measure_integral_using(claim, Some(theorem))
    }

    fn decide_measure_integral_using(
        &self,
        claim: MeasureIntegralClaim,
        theorem: Option<ProductIntegralTheorem>,
    ) -> MeasureIntegralDecision {
        let build = || -> Result<MeasureIntegralCertificate, MeasureIntegralUnknown> {
            use MeasureIntegralUnknown as Missing;
            let plan = measure_plan(&claim).ok_or(Missing::UnsupportedForm)?;
            check_finite_inputs(self, &claim)?;
            let measure = plan
                .leaves
                .iter()
                .map(|factor| {
                    match factor {
                        | MeasureExpr::Declared(name) => {
                            ContractProof::derive(
                                self,
                                MeasureContract::SigmaFiniteBorel(Arc::clone(name)),
                            )
                            .map(Some)
                            .ok_or_else(|| Missing::SigmaFinite(Arc::clone(name)))
                        },
                        | _ => Ok(None),
                    }
                })
                .collect::<Result<Vec<_>, _>>()?;
            let region = RegionProof::derive(self, &plan.regions, &claim.ambient)
                .ok_or(Missing::RegionMeasurability)?;
            let densities = plan
                .densities
                .iter()
                .map(|density| DensityProof::derive(self, density, &claim.ambient))
                .collect::<Option<_>>()
                .ok_or(Missing::Integrability)?;
            let evidence = self
                .measure_integrability(&claim, &plan, theorem)
                .ok_or(Missing::Integrability)?;
            Ok(MeasureIntegralCertificate {
                claim,
                measure,
                region,
                densities,
                evidence,
            })
        };
        match build() {
            | Ok(certificate) => MeasureIntegralDecision::Proven(Box::new(certificate)),
            | Err(reason) => MeasureIntegralDecision::Unknown(reason),
        }
    }

    fn measure_integrability(
        &self,
        claim: &MeasureIntegralClaim,
        plan: &MeasurePlan<'_>,
        theorem: Option<ProductIntegralTheorem>,
    ) -> Option<IntegralEvidence> {
        use ProductIntegralTheorem::Fubini;
        use ProductIntegralTheorem::Tonelli;
        let constraints = plan.conjunctive_constraints();
        let integrand = plan.integrand(claim);
        let regularity = |property| {
            match self.decide_regularity_in_region(
                Arc::clone(&integrand),
                &claim.ambient,
                &constraints,
                property,
            ) {
                | RegularityDecision::Proven(proof) => Some(proof),
                | RegularityDecision::Missing(_) => None,
            }
        };
        if theorem != Some(Tonelli) {
            if let Some(measures) = plan
                .leaves
                .iter()
                .map(|factor| {
                    match factor {
                        | MeasureExpr::Declared(name) => {
                            declared_comparison(self, name, true).map(Some)
                        },
                        | MeasureExpr::Lebesgue | MeasureExpr::CountingIntegers => Some(None),
                        | _ => None,
                    }
                })
                .collect::<Option<Vec<_>>>()
                && let Some(comparison) = convergence_claim(claim, plan, &measures)
                && let Some(convergence) = self.measure_comparison(comparison, &plan.regions)
            {
                return Some(IntegralEvidence::Dominated {
                    measures,
                    convergence,
                });
            }
            if let Some(finite) = plan
                .leaves
                .iter()
                .zip(&claim.ambient)
                .map(|(factor, axis)| finite_measure(self, factor, axis))
                .collect::<Option<Vec<_>>>()
                && let (Some(measurable), Some(bound)) = (
                    regularity(Regularity::Measurable),
                    regularity(Regularity::UniformlyBounded),
                )
            {
                return Some(IntegralEvidence::Bounded {
                    measurable,
                    bound,
                    finite,
                });
            }
        }
        if theorem == Some(Fubini) {
            return None;
        }
        Some(IntegralEvidence::Nonnegative {
            measurable: regularity(Regularity::Measurable)?,
            sign: regularity(Regularity::Nonnegative)?,
        })
    }

    fn measure_comparison(
        &self,
        comparison: ConvergenceClaim,
        regions: &[MeasureRegion],
    ) -> Option<AbsoluteProductProof> {
        if let ConvergenceDecision::Proven(proof) =
            self.decide_improper_convergence(comparison.clone())
            && proof.conclusion() == ConvergenceConclusion::Absolute
        {
            return Some(AbsoluteProductProof::Ambient(Box::new(proof)));
        }
        if regions.iter().all(is_unrestricted) {
            return None;
        }
        let region = MeasureRegion::And(regions.to_vec());
        RestrictedChartCertificate::derive(self, comparison, &region)
            .map(|proof| AbsoluteProductProof::Restricted(Box::new(proof)))
    }

    /// Recheck the measure, indicator region and integrability derivation.
    #[must_use]
    pub fn check_measure_integral(
        &self,
        claim: &MeasureIntegralClaim,
        proof: &MeasureIntegralCertificate,
    ) -> bool {
        self.check_measure_integral_using(claim, proof, &mut Replay::Fast)
    }

    /// Recheck and preserve only the used lexical measure and analytic premises.
    #[must_use]
    pub fn check_measure_integral_with_support(
        &self,
        claim: &MeasureIntegralClaim,
        proof: &MeasureIntegralCertificate,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_measure_integral_using(claim, proof, replay))
    }

    fn check_measure_integral_using(
        &self,
        claim: &MeasureIntegralClaim,
        proof: &MeasureIntegralCertificate,
        replay: &mut Replay<'_>,
    ) -> bool {
        if &proof.claim != claim || check_finite_inputs(self, claim).is_err() {
            return false;
        }
        let Some(plan) = measure_plan(claim) else {
            return false;
        };
        replay.real_inputs(|names| names.extend(claim.outer_symbols.iter().cloned()));
        if proof.measure.len() != plan.leaves.len()
            || !plan
                .leaves
                .iter()
                .zip(&proof.measure)
                .all(|(factor, access)| {
                    match (factor, access) {
                        | (MeasureExpr::Declared(name), Some(proof)) => {
                            proof.requirement == MeasureContract::SigmaFiniteBorel(Arc::clone(name))
                                && proof.check(self, replay)
                        },
                        | (MeasureExpr::Declared(_), None) => false,
                        | (
                            MeasureExpr::Lebesgue
                            | MeasureExpr::CountingIntegers
                            | MeasureExpr::FiniteAtomic(_),
                            None,
                        ) => true,
                        | _ => false,
                    }
                })
            || !proof
                .region
                .check(self, &plan.regions, &claim.ambient, replay)
        {
            return false;
        }
        if plan.densities.len() != proof.densities.len()
            || !plan
                .densities
                .iter()
                .zip(&proof.densities)
                .all(|(source, proof)| proof.check(self, source, &claim.ambient, replay))
        {
            return false;
        }
        let integrand = plan.integrand(claim);
        let constraints = plan.conjunctive_constraints();
        let verify = |replay: &mut Replay<'_>, property, proof| {
            replay.subproof(
                || {
                    self.check_region_regularity(
                        &integrand,
                        &claim.ambient,
                        &constraints,
                        property,
                        proof,
                    )
                },
                || {
                    self.check_region_regularity_with_support(
                        &integrand,
                        &claim.ambient,
                        &constraints,
                        property,
                        proof,
                    )
                },
            )
        };
        match &proof.evidence {
            | IntegralEvidence::Nonnegative { measurable, sign } => {
                verify(replay, Regularity::Measurable, measurable)
                    && verify(replay, Regularity::Nonnegative, sign)
            },
            | IntegralEvidence::Bounded {
                measurable,
                bound,
                finite,
            } => {
                finite.len() == plan.leaves.len()
                    && plan.leaves.iter().zip(&claim.ambient).zip(finite).all(
                        |((factor, axis), proof)| {
                            check_finite_measure(self, factor, axis, proof, replay)
                        },
                    )
                    && verify(replay, Regularity::Measurable, measurable)
                    && verify(replay, Regularity::UniformlyBounded, bound)
            },
            | IntegralEvidence::Dominated {
                measures,
                convergence,
            } => {
                let Some(comparison) = convergence_claim(claim, &plan, measures) else {
                    return false;
                };
                measures
                    .iter()
                    .flatten()
                    .all(|proof| proof.check(self, replay))
                    && match convergence {
                        | AbsoluteProductProof::Ambient(proof) => {
                            proof.conclusion() == ConvergenceConclusion::Absolute
                                && replay.improper_convergence(self, &comparison, proof)
                        },
                        | AbsoluteProductProof::Restricted(proof) => {
                            let region = MeasureRegion::And(plan.regions);
                            proof.check(self, &comparison, &region, replay)
                        },
                    }
            },
        }
    }
}

fn is_unrestricted(region: &MeasureRegion) -> bool {
    match region {
        | MeasureRegion::All => true,
        | MeasureRegion::And(regions) => regions.iter().all(is_unrestricted),
        | _ => false,
    }
}

fn check_finite_inputs(
    context: &Context,
    claim: &MeasureIntegralClaim,
) -> Result<(), MeasureIntegralUnknown> {
    if let Some(name) = claim
        .outer_symbols
        .iter()
        .find(|name| !context.declares_real(name))
    {
        return Err(MeasureIntegralUnknown::RealScalar(Arc::clone(name)));
    }
    Ok(())
}

fn compact(axis: &BoxAxis) -> bool {
    axis.lower.is_some() && axis.upper.is_some()
}

fn declared_comparison(
    context: &Context,
    name: &str,
    density: bool,
) -> Option<ContractProof> {
    let mut candidates = Vec::new();
    for premise in &context.predicates {
        premise.visit_atoms(|atom| {
            if let Predicate::Analytic(AnalyticPredicate::Measure(contract)) = atom
                && contract.name() == name
                && contract.valid()
            {
                match contract {
                    | MeasureContract::MassAtMost { bound, .. } if !density => {
                        candidates.push((bound.clone(), contract.clone()))
                    },
                    | MeasureContract::LebesgueDominated { density: bound, .. } if density => {
                        candidates.push((bound.clone(), contract.clone()))
                    },
                    | _ => {},
                }
            }
        });
    }
    candidates.sort_by(|(a, _), (b, _)| a.cmp(b));
    candidates
        .into_iter()
        .find_map(|(_, candidate)| ContractProof::derive(context, candidate))
}

fn finite_measure(
    context: &Context,
    measure: &MeasureExpr,
    axis: &BoxAxis,
) -> Option<FiniteMeasure> {
    match measure {
        | MeasureExpr::Lebesgue | MeasureExpr::CountingIntegers if compact(axis) => {
            Some(FiniteMeasure::FiniteInterval)
        },
        | MeasureExpr::FiniteAtomic(_) => Some(FiniteMeasure::FiniteAtomic),
        | MeasureExpr::Declared(name) => {
            declared_comparison(context, name, false)
                .or_else(|| {
                    if compact(axis) {
                        declared_comparison(context, name, true)
                    } else {
                        None
                    }
                })
                .map(FiniteMeasure::Contract)
        },
        | _ => None,
    }
}

fn check_finite_measure(
    context: &Context,
    measure: &MeasureExpr,
    axis: &BoxAxis,
    proof: &FiniteMeasure,
    replay: &mut Replay<'_>,
) -> bool {
    match (measure, proof) {
        | (
            MeasureExpr::Lebesgue | MeasureExpr::CountingIntegers,
            FiniteMeasure::FiniteInterval,
        ) => compact(axis),
        | (MeasureExpr::FiniteAtomic(_), FiniteMeasure::FiniteAtomic) => true,
        | (MeasureExpr::Declared(name), FiniteMeasure::Contract(contract)) => {
            contract.requirement.name() == name.as_ref()
                && (matches!(contract.requirement, MeasureContract::MassAtMost { .. })
                    || compact(axis)
                        && matches!(
                            contract.requirement,
                            MeasureContract::LebesgueDominated { .. }
                        ))
                && contract.check(context, replay)
        },
        | _ => false,
    }
}

fn convergence_claim(
    claim: &MeasureIntegralClaim,
    plan: &MeasurePlan<'_>,
    proofs: &[Option<ContractProof>],
) -> Option<ConvergenceClaim> {
    if plan.leaves.len() != proofs.len() {
        return None;
    }
    let measures = plan.leaves.iter().zip(proofs).map(|(source, proof)| match (source, proof) {
        (MeasureExpr::Lebesgue, None) => Some(ConvergenceMeasure::Lebesgue),
        (MeasureExpr::CountingIntegers, None) => Some(ConvergenceMeasure::Counting),
        (MeasureExpr::Declared(name), Some(proof)) if
            matches!(&proof.requirement, MeasureContract::LebesgueDominated { name: proved, .. } if proved == name) => Some(ConvergenceMeasure::Lebesgue),
        _ => None,
    }).collect::<Option<_>>()?;
    Some(ConvergenceClaim {
        expression: plan.integrand(claim),
        axes: claim.ambient.clone(),
        measures,
        geometric_factors: Vec::new(),
        outer_symbols: claim.outer_symbols.clone(),
    })
}
