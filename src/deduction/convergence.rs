//! Quantitative absolute integrability on rectangular Lebesgue and counting
//! domains. Decay is proved by exact comparison on verified tail covers.
//! Divergence of the absolute integral remains distinct from ordinary
//! one-dimensional improper divergence.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked rectangular claim dimensions"
)]

mod endpoints;
mod estimate;
mod hyperplane;
mod interior;
mod oscillation;
mod piecewise;
mod polynomial;
pub use polynomial::root_free as polynomial_root_free;
mod separable;
mod tails;
#[cfg(test)]
mod tests;

use std::collections::BTreeSet;
use std::sync::Arc;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::AnalyticExpr;
use super::AnalyticOperator as Op;
use super::BoxAxis;
use super::BoxEndpoint;
use super::Context;
use super::MeasureRegion;
use super::ProofSupport;
use super::Rational;
use super::RealForm;
use super::Regularity;
use super::RegularityCertificate;
use super::RegularityDecision;
use super::RegularityRequirement;
use super::support::Replay;
use estimate::Estimate;
use estimate::Sign;
pub(super) use estimate::total_affine;
pub use hyperplane::AffineNullHyperplane;
pub use hyperplane::JointNullSetCertificate;
use hyperplane::JointSingularProof;
pub use hyperplane::NullChart;
pub use hyperplane::PolynomialChart;
use interior::InteriorProof;
use oscillation::OscillatoryComparison;
pub use piecewise::PiecewiseConvergenceCertificate;
pub use piecewise::PiecewiseConvergenceClaim;
use separable::SeparableProof;

const MAX_AXES: usize = 4;
const MAX_NODES: usize = 192;
const MAX_DEPTH: usize = 45;
const MAX_RADIUS_STEPS: usize = 24;

/// The measure of one bound coordinate in the rectangular claim.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConvergenceMeasure {
    /// Real Lebesgue measure, including improper endpoints when unbounded.
    Lebesgue,
    /// Counting measure on the integers in the axis interval.
    Counting,
}

/// A separate factor `ratio^k` on an integer coordinate. The absolute
/// convergence proof uses `|ratio|`; ordinary divergence accounts for sign.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct GeometricFactor {
    /// The lexical coordinate slot of the integer exponent.
    pub coordinate: usize,
    /// An exact nonzero real ratio.
    pub ratio: Rational,
}

/// An independent rectangular convergence request. The expression is
/// interpreted with slot coordinates in `axes` order.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ConvergenceClaim {
    /// The amplitude, before any additional exact geometric factors.
    pub expression: Arc<AnalyticExpr>,
    /// Rectangular domain. An absent endpoint is an unbounded side.
    pub axes: Vec<BoxAxis>,
    /// Product measure in coordinate order.
    pub measures: Vec<ConvergenceMeasure>,
    /// Exact factors `q^k`, with at most one per counting axis.
    pub geometric_factors: Vec<GeometricFactor>,
    /// Finite outer symbols required by the original lowering, including
    /// input symbols eliminated by exact normalization of a boundary.
    pub outer_symbols: BTreeSet<Arc<str>>,
}

/// Strength of the mathematical conclusion of a checked comparison.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum ConvergenceConclusion {
    /// The integral or sum of the magnitude is finite.
    Absolute,
    /// The ordinary one-dimensional improper integral or series converges.
    /// Absolute convergence is unresolved by the checked comparison.
    Convergent,
    /// Ordinary convergence and divergence of the absolute integral or sum
    /// are both proved.
    Conditional,
    /// A positive-measure subdomain has divergent magnitude. Conditional
    /// convergence of the signed integral or series is still open.
    NotAbsolute,
    /// An ordinary one-dimensional improper integral or series cannot
    /// converge, with the two unbounded endpoints treated independently.
    Divergent,
}

/// Why the current comparison did not discharge a convergence claim.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ConvergenceUnknown {
    /// The expression, measure or axis arity lies outside the checked syntax.
    UnsupportedForm,
    /// A noncompact cover requires exact rational finite endpoints.
    UnsupportedBounds,
    /// A finite parameter does not have a real declaration.
    RealScalar(Arc<str>),
    /// The bounded core lacks a regularity proof.
    Core(RegularityRequirement),
    /// The available rigorous tail comparisons give no conclusion.
    TailComparison,
}

/// Result of bounded checked convergence search.
#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(
    clippy::large_enum_variant,
    reason = "The public convergence decision exposes the owned certificate directly to callers and replay."
)]
pub enum ConvergenceDecision {
    /// An independently replayable analytic judgment.
    Proven(ConvergenceCertificate),
    /// Neither a convergence proof nor a divergence proof was established.
    Unknown(ConvergenceUnknown),
}

/// A proof completely tied to the concrete expression, domain and measure.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ConvergenceCertificate {
    claim: ConvergenceClaim,
    evidence: Evidence,
}

/// The comparison is valid only on its checked measure indicator. It can
/// never be replayed as unconditional convergence on the ambient product.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct RestrictedChartCertificate {
    claim: ConvergenceClaim,
    proof: JointSingularProof,
}

impl RestrictedChartCertificate {
    pub(super) fn derive(
        context: &Context,
        claim: ConvergenceClaim,
        region: &MeasureRegion,
    ) -> Option<Self> {
        validate(context, &claim).ok()?;
        let proof = JointSingularProof::derive_on(context, &claim, Some(region))?;
        Some(Self { claim, proof })
    }

    pub(super) fn check(
        &self,
        context: &Context,
        claim: &ConvergenceClaim,
        region: &MeasureRegion,
        replay: &mut Replay<'_>,
    ) -> bool {
        if claim != &self.claim || validate(context, claim).is_err() {
            return false;
        }
        replay.real_inputs(|names| names.extend(claim.outer_symbols.iter().cloned()));
        self.proof.check_on(context, claim, Some(region), replay)
    }

    pub(super) fn polynomial_charts(&self) -> Vec<&PolynomialChart> {
        self.proof.polynomial_charts().collect()
    }

    pub(super) fn quantitative_bound(&self) -> Option<Rational> {
        self.proof.quantitative_bound(&self.claim)
    }

    pub(super) fn joint_null_tube_bound(
        &self,
        radius: &Rational,
    ) -> Option<Rational> {
        self.proof.tube_bound(&self.claim, radius)
    }
}

impl ConvergenceCertificate {
    /// The concrete claim replayed by this certificate.
    #[must_use]
    pub const fn claim(&self) -> &ConvergenceClaim {
        &self.claim
    }

    /// The exact strength of the certificate.
    #[must_use]
    pub const fn conclusion(&self) -> ConvergenceConclusion {
        match &self.evidence {
            | Evidence::Compact(_)
            | Evidence::Cover { .. }
            | Evidence::Separable(_)
            | Evidence::Hyperplane(_) => ConvergenceConclusion::Absolute,
            | Evidence::Endpoints { conclusion, .. } | Evidence::Interior { conclusion, .. } => {
                *conclusion
            },
            | Evidence::Oscillatory { conclusion, .. } => *conclusion,
            | Evidence::Divergence { ordinary: true, .. } => ConvergenceConclusion::Divergent,
            | Evidence::Divergence { ordinary: false, .. } => ConvergenceConclusion::NotAbsolute,
        }
    }

    /// Whether this proof uses finite-null extension on real coordinates.
    /// A consumer with pointwise semantics must use the strict checker.
    #[must_use]
    pub const fn requires_null_extension(&self) -> bool {
        matches!(
            self.evidence,
            Evidence::Separable(_) | Evidence::Hyperplane(_)
        ) || matches!(
            (&self.evidence, self.claim.measures.as_slice()),
            (Evidence::Interior { .. }, [ConvergenceMeasure::Lebesgue]),
        )
    }

    /// Replayed single-level charts defined on the full product box.
    #[must_use]
    pub fn null_charts(&self) -> Vec<&NullChart> {
        match &self.evidence {
            | Evidence::Hyperplane(proof) => proof.charts().collect(),
            | _ => Vec::new(),
        }
    }

    /// Replayed polynomial charts with their own exact source boxes.
    #[must_use]
    pub fn polynomial_charts(&self) -> Vec<&PolynomialChart> {
        match &self.evidence {
            | Evidence::Hyperplane(proof) => proof.polynomial_charts().collect(),
            | _ => Vec::new(),
        }
    }

    /// Largest number of independent transverse levels in a checked joint
    /// singular cell. Each singular summand has its own cover.
    #[must_use]
    pub fn joint_transverse_rank(&self) -> Option<usize> {
        let Evidence::Hyperplane(proof) = &self.evidence else {
            return None;
        };
        proof.max_rank()
    }

    /// The replayed transverse Lebesgue chart for a joint affine null set.
    #[must_use]
    pub fn affine_null_hyperplane(&self) -> Option<&AffineNullHyperplane> {
        let Evidence::Hyperplane(proof) = &self.evidence else {
            return None;
        };
        proof.hyperplane()
    }

    /// Absolute mass bound on the union of the level tubes
    /// `|L_i(x)| <= epsilon` in their respective certified chart domains.
    #[must_use]
    pub fn joint_null_tube_bound(
        &self,
        epsilon: &Rational,
    ) -> Option<Rational> {
        let Evidence::Hyperplane(proof) = &self.evidence else {
            return None;
        };
        proof.tube_bound(&self.claim, epsilon)
    }

    /// Absolute mass bound on the tube around a single affinely verified
    /// exception. The radius is in units of its normalized affine form.
    #[must_use]
    pub fn hyperplane_tube_bound(
        &self,
        epsilon: &Rational,
    ) -> Option<Rational> {
        self.affine_null_hyperplane()?;
        self.joint_null_tube_bound(epsilon)
    }

    /// A uniform upper bound for the same tube in each fixed section of
    /// a transverse Lebesgue coordinate, before integrating other axes.
    #[must_use]
    pub fn hyperplane_section_bound(
        &self,
        coordinate: usize,
        epsilon: &Rational,
    ) -> Option<Rational> {
        let Evidence::Hyperplane(proof) = &self.evidence else {
            return None;
        };
        proof.section_bound(&self.claim, coordinate, epsilon)
    }

    /// Isolating intervals for the exact exceptional points on one real
    /// coordinate of a replayed improper proof. Each interval describes a
    /// single algebraic root, so a product excludes a finite union of
    /// coordinate fibers through those points.
    #[must_use]
    pub fn null_fiber_intervals(
        &self,
        coordinate: usize,
    ) -> Option<Vec<(&Rational, &Rational)>> {
        match &self.evidence {
            | Evidence::Separable(proof) => proof.factor(coordinate)?.null_fiber_intervals(0),
            | Evidence::Interior { .. } if coordinate == 0 && self.requires_null_extension() => {
                self.isolated_root_intervals()
            },
            | _ => None,
        }
    }

    /// Replayed rational intervals that each isolate one interior event.
    /// A Lebesgue proof using these cells requires finite-null extension.
    #[must_use]
    pub fn isolated_root_intervals(&self) -> Option<Vec<(&Rational, &Rational)>> {
        let Evidence::Interior { proof, .. } = &self.evidence else {
            return None;
        };
        Some(proof.root_intervals().collect())
    }

    /// A rational bound for the full absolute integral when every finite
    /// cell also admitted a numeric bound. Replay the proof before use.
    #[must_use]
    pub fn quantitative_bound(&self) -> Option<Rational> {
        if let Evidence::Hyperplane(proof) = &self.evidence {
            return proof.quantitative_bound(&self.claim);
        }
        if let Evidence::Separable(proof) = &self.evidence {
            return proof.quantitative_bound();
        }
        if let Evidence::Interior {
            proof,
            conclusion: ConvergenceConclusion::Absolute,
        } = &self.evidence
        {
            return proof.quantitative_bound();
        }
        if let Evidence::Endpoints {
            pieces,
            conclusion: ConvergenceConclusion::Absolute,
        } = &self.evidence
        {
            return pieces.iter().map(Self::quantitative_bound).sum();
        }
        let Evidence::Cover { radius, pieces } = &self.evidence else {
            return None;
        };
        let cells = cells(&self.claim, radius)?;
        let factors = ratios(&self.claim, true)?;
        covered_bound(pieces, &cells, &self.claim, &factors, None)
    }

    /// A rational bound on the magnitude outside a later radius along one
    /// axis, with all other coordinates integrated or summed. The radius
    /// must lie beyond this proof's finite core. Replay the proof before use.
    #[must_use]
    pub fn tail_bound(
        &self,
        coordinate: usize,
        radius: &Rational,
    ) -> Option<Rational> {
        if radius.denom() <= &0.into() || coordinate >= self.claim.axes.len() {
            return None;
        }
        if let Evidence::Separable(proof) = &self.evidence {
            return proof.tail_bound(coordinate, radius);
        }
        if let Evidence::Interior {
            proof,
            conclusion: ConvergenceConclusion::Absolute,
        } = &self.evidence
        {
            return proof.far_tail_bound(radius);
        }
        if let Evidence::Endpoints {
            pieces,
            conclusion: ConvergenceConclusion::Absolute,
        } = &self.evidence
        {
            let cells = endpoints::split(&self.claim)?;
            let mut total = Rational::zero();
            for (cell, proof) in cells.iter().zip(pieces) {
                if cell.within_radius(coordinate, radius) {
                    continue;
                }
                if cell.inverted(coordinate) {
                    return None;
                }
                total += proof.tail_bound(coordinate, radius)?;
            }
            return Some(total);
        }
        let Evidence::Cover {
            radius: proved,
            pieces,
        } = &self.evidence
        else {
            return None;
        };
        if radius < proved {
            return None;
        }
        let cells = cells(&self.claim, proved)?;
        let factors = ratios(&self.claim, true)?;
        covered_bound(
            pieces,
            &cells,
            &self.claim,
            &factors,
            Some((coordinate, radius)),
        )
    }

    /// Bound the absolute mass within `distance` of a finite open
    /// `endpoint` on `coordinate` after replay. A smaller cutoff can be
    /// required so that transformed tail estimates apply.
    #[must_use]
    pub fn endpoint_bound(
        &self,
        coordinate: usize,
        endpoint: &Rational,
        distance: &Rational,
    ) -> Option<Rational> {
        if endpoint.denom() <= &0.into() || distance.denom() <= &0.into() {
            return None;
        }
        let Evidence::Endpoints {
            pieces,
            conclusion: ConvergenceConclusion::Absolute,
        } = &self.evidence
        else {
            return None;
        };
        let cells = endpoints::split(&self.claim)?;
        let mut matched = false;
        let mut total = Rational::zero();
        for (cell, proof) in cells.iter().zip(pieces) {
            if cell.at_endpoint(coordinate, endpoint) {
                matched = true;
                let cut = cell.endpoint_radius(coordinate, endpoint, distance)?;
                total += proof.tail_bound(coordinate, &cut)?;
            }
        }
        matched.then_some(total)
    }

    /// Bound the signed remainder at a replayed one-dimensional finite
    /// open endpoint. The distance may need to be below the local cutoff.
    #[must_use]
    pub fn signed_endpoint_bound(
        &self,
        endpoint: &Rational,
        distance: &Rational,
    ) -> Option<Rational> {
        if self.claim.axes.len() != 1
            || endpoint.denom() <= &0.into()
            || distance.denom() <= &0.into()
            || !matches!(
                self.conclusion(),
                ConvergenceConclusion::Absolute
                    | ConvergenceConclusion::Conditional
                    | ConvergenceConclusion::Convergent
            )
        {
            return None;
        }
        let Evidence::Endpoints { pieces, .. } = &self.evidence else {
            return None;
        };
        let cells = endpoints::split(&self.claim)?;
        let (cell, proof) = cells
            .iter()
            .zip(pieces)
            .find(|(cell, _)| cell.at_endpoint(0, endpoint))?;
        let radius = cell.endpoint_radius(0, endpoint, distance)?;
        proof.signed_tail_bound(&radius)
    }

    /// Bound the magnitude of the signed remainder beyond `radius`
    /// for a replayed one-dimensional convergence certificate. The
    /// bound sums the estimates for both infinite tails when present.
    #[must_use]
    pub fn signed_tail_bound(
        &self,
        radius: &Rational,
    ) -> Option<Rational> {
        if self.claim.axes.len() != 1 || radius.denom() <= &0.into() {
            return None;
        }
        if let Evidence::Endpoints { pieces, .. } = &self.evidence {
            if !matches!(
                self.conclusion(),
                ConvergenceConclusion::Absolute
                    | ConvergenceConclusion::Conditional
                    | ConvergenceConclusion::Convergent
            ) {
                return None;
            }
            let cells = endpoints::split(&self.claim)?;
            let mut total = Rational::zero();
            for (cell, proof) in cells.iter().zip(pieces) {
                if !cell.within_radius(0, radius) {
                    if cell.inverted(0) {
                        return None;
                    }
                    total += proof.signed_tail_bound(radius)?;
                }
            }
            return Some(total);
        }
        let Evidence::Oscillatory {
            radius: proved,
            pieces,
            conclusion,
        } = &self.evidence
        else {
            return self.tail_bound(0, radius);
        };
        if radius < proved || *conclusion == ConvergenceConclusion::Divergent {
            return None;
        }
        let partition = cells(&self.claim, proved)?;
        let factors = ratios(&self.claim, true)?;
        let mut total = Rational::zero();
        for (piece, cell) in pieces.iter().zip(&partition) {
            if !matches!(cell.as_slice(), [Part::Tail { .. }]) {
                continue;
            }
            match piece {
                | OscillatoryPiece::Tail(OscillatoryComparison::Convergent(proof)) => {
                    total += proof.remainder(radius)?;
                },
                | OscillatoryPiece::Tail(OscillatoryComparison::Divergent) => return None,
                | OscillatoryPiece::Absolute(proof) => {
                    total += covered_bound(
                        std::slice::from_ref(proof),
                        std::slice::from_ref(cell),
                        &self.claim,
                        &factors,
                        Some((0, radius)),
                    )?;
                },
            }
        }
        Some(total)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Evidence {
    Compact(CoreProof),
    Hyperplane(JointSingularProof),
    Separable(SeparableProof),
    Interior {
        proof: InteriorProof,
        conclusion: ConvergenceConclusion,
    },
    Endpoints {
        pieces: Vec<ConvergenceCertificate>,
        conclusion: ConvergenceConclusion,
    },
    Oscillatory {
        radius: Rational,
        pieces: Vec<OscillatoryPiece>,
        conclusion: ConvergenceConclusion,
    },
    Cover {
        radius: Rational,
        pieces: Vec<Piece>,
    },
    Divergence {
        radius: Rational,
        cell: usize,
        witness: Estimate,
        ordinary: bool,
        coverage: Vec<Piece>,
    },
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum OscillatoryPiece {
    Absolute(Piece),
    Tail(OscillatoryComparison),
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct CoreProof {
    continuous: RegularityCertificate,
    bounded: RegularityCertificate,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Piece {
    Empty,
    Core(Box<CoreProof>),
    Estimated(Box<Estimate>),
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Part {
    Core {
        lower: Rational,
        upper: Rational,
        lower_closed: bool,
        upper_closed: bool,
    },
    Tail {
        negative: bool,
        start: Rational,
    },
}

impl Part {
    fn finite_axis(&self) -> Option<BoxAxis> {
        let Self::Core {
            lower,
            upper,
            lower_closed,
            upper_closed,
        } = self
        else {
            return None;
        };
        let endpoint = |value: &Rational, closed: bool| {
            let form = RealForm::constant(value.clone());
            if closed {
                BoxEndpoint::Closed(form)
            } else {
                BoxEndpoint::Open(form)
            }
        };
        Some(BoxAxis {
            lower: Some(endpoint(lower, *lower_closed)),
            upper: Some(endpoint(upper, *upper_closed)),
        })
    }
}

impl Context {
    /// Finds exact sufficient comparisons on the given measure domain.
    #[must_use]
    pub fn decide_convergence(
        &self,
        claim: ConvergenceClaim,
    ) -> ConvergenceDecision {
        self.decide_convergence_using(claim, false)
    }

    /// Checks ordinary one-dimensional improper convergence with independent
    /// limits on both sides of each interior event. For Lebesgue measure
    /// this admits extension across the finite certified null set. An
    /// exactly separable product may also use these real coordinate fibers
    /// after every factor has proved absolute convergence.
    #[must_use]
    pub fn decide_improper_convergence(
        &self,
        claim: ConvergenceClaim,
    ) -> ConvergenceDecision {
        self.decide_convergence_using(claim, true)
    }

    fn decide_convergence_using(
        &self,
        claim: ConvergenceClaim,
        improper: bool,
    ) -> ConvergenceDecision {
        let direct = self.find_convergence_with_endpoints(&claim);
        if matches!(
            direct,
            Err(ConvergenceUnknown::TailComparison | ConvergenceUnknown::Core(_))
                | Ok(Evidence::Divergence { ordinary: false, .. })
        ) && permits_interior(&claim, improper)
            && let Some(proof) = InteriorProof::derive(self, &claim)
            && let Some(conclusion) = proof.conclusion()
        {
            return ConvergenceDecision::Proven(ConvergenceCertificate {
                claim,
                evidence: Evidence::Interior { proof, conclusion },
            });
        }
        if improper
            && claim.axes.len() > 1
            && matches!(
                direct,
                Err(ConvergenceUnknown::TailComparison | ConvergenceUnknown::Core(_))
            )
            && let Some(proof) = SeparableProof::derive(self, &claim)
        {
            return ConvergenceDecision::Proven(ConvergenceCertificate {
                claim,
                evidence: Evidence::Separable(proof),
            });
        }
        if improper
            && matches!(
                direct,
                Err(ConvergenceUnknown::TailComparison | ConvergenceUnknown::Core(_))
            )
            && let Some(proof) = JointSingularProof::derive(self, &claim)
        {
            return ConvergenceDecision::Proven(ConvergenceCertificate {
                claim,
                evidence: Evidence::Hyperplane(proof),
            });
        }
        match direct {
            | Ok(evidence) => {
                ConvergenceDecision::Proven(ConvergenceCertificate { claim, evidence })
            },
            | Err(reason) => ConvergenceDecision::Unknown(reason),
        }
    }

    /// Rechecks the exact tail comparisons and all compact-core laws.
    #[must_use]
    pub fn check_convergence(
        &self,
        claim: &ConvergenceClaim,
        proof: &ConvergenceCertificate,
    ) -> bool {
        self.check_convergence_using(claim, proof, &mut Replay::Fast)
    }

    /// Replays the convergence proof and reports the finite symbols and
    /// lexical premises used by any checked compact-core subproofs.
    #[must_use]
    pub fn check_convergence_with_support(
        &self,
        claim: &ConvergenceClaim,
        proof: &ConvergenceCertificate,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_convergence_using(claim, proof, replay))
    }

    /// Replay an ordinary improper convergence proof which may use a
    /// finite-null Lebesgue extension.
    #[must_use]
    pub fn check_improper_convergence(
        &self,
        claim: &ConvergenceClaim,
        proof: &ConvergenceCertificate,
    ) -> bool {
        self.check_convergence_with_policy(claim, proof, true, &mut Replay::Fast)
    }

    /// Replay improper convergence and recover the same lexical support
    /// as the strict checker, with the explicit finite-null extension rule.
    #[must_use]
    pub fn check_improper_convergence_with_support(
        &self,
        claim: &ConvergenceClaim,
        proof: &ConvergenceCertificate,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_convergence_with_policy(claim, proof, true, replay))
    }

    fn find_convergence_with_endpoints(
        &self,
        claim: &ConvergenceClaim,
    ) -> Result<Evidence, ConvergenceUnknown> {
        let direct = self.find_ordinary_convergence(claim);
        if !matches!(
            direct,
            Err(ConvergenceUnknown::TailComparison | ConvergenceUnknown::Core(_))
                | Ok(Evidence::Divergence { ordinary: false, .. })
        ) {
            return direct;
        }
        let Some(cells) = endpoints::split(claim) else {
            return direct;
        };
        let certificates = cells
            .into_iter()
            .map(|cell| {
                let evidence = self.find_ordinary_convergence(&cell.claim)?;
                Ok(ConvergenceCertificate {
                    claim: cell.claim,
                    evidence,
                })
            })
            .collect::<Result<Vec<_>, ConvergenceUnknown>>();
        let Ok(pieces) = certificates else {
            return direct;
        };
        let conclusion = endpoints::conclusion(&pieces);
        Ok(Evidence::Endpoints { pieces, conclusion })
    }

    fn find_ordinary_convergence(
        &self,
        claim: &ConvergenceClaim,
    ) -> Result<Evidence, ConvergenceUnknown> {
        let direct = self.find_convergence(claim);
        if matches!(
            direct,
            Err(ConvergenceUnknown::TailComparison | ConvergenceUnknown::Core(_))
                | Ok(Evidence::Divergence { ordinary: false, .. })
        ) && let Some(proof) = self.find_oscillatory_convergence(claim)
        {
            return Ok(proof);
        }
        direct
    }

    fn find_oscillatory_convergence(
        &self,
        claim: &ConvergenceClaim,
    ) -> Option<Evidence> {
        if claim.axes.len() != 1 || compact_axes(&claim.axes) {
            return None;
        }
        let mut radius = initial_radius(&claim.axes)?;
        let signed = ratios(claim, false)?;
        let absolute: Vec<_> = signed.iter().map(Signed::abs).collect();
        for _ in 0..MAX_RADIUS_STEPS {
            let partition = cells(claim, &radius)?;
            let mut pieces = Vec::with_capacity(partition.len());
            for cell in &partition {
                if let Ok(piece) = self.prove_piece(claim, cell)
                    && piece_absolute(&piece, cell, claim, &absolute)
                {
                    pieces.push(OscillatoryPiece::Absolute(piece));
                } else if let Some(proof) =
                    oscillation::compare(claim, cell.first()?, signed.first()?)
                {
                    pieces.push(OscillatoryPiece::Tail(proof));
                } else {
                    break;
                }
            }
            if pieces.len() == partition.len()
                && pieces
                    .iter()
                    .any(|piece| matches!(piece, OscillatoryPiece::Tail(_)))
            {
                let conclusion = oscillatory_conclusion(&pieces);
                return Some(Evidence::Oscillatory {
                    radius,
                    pieces,
                    conclusion,
                });
            }
            radius *= Rational::from_integer(2.into());
        }
        None
    }

    fn find_convergence(
        &self,
        claim: &ConvergenceClaim,
    ) -> Result<Evidence, ConvergenceUnknown> {
        validate(self, claim)?;
        let compact = compact_axes(&claim.axes);
        let initial = initial_radius(&claim.axes);
        if compact && initial.is_none() {
            return Ok(Evidence::Compact(self.prove_core(claim, &claim.axes)?));
        }
        let mut radius = initial.ok_or(ConvergenceUnknown::UnsupportedBounds)?;
        let signed = ratios(claim, false).ok_or(ConvergenceUnknown::UnsupportedForm)?;
        let absolute: Vec<_> = signed.iter().map(Signed::abs).collect();
        let iterations = if compact {
            1
        } else {
            MAX_RADIUS_STEPS
        };
        let mut core_missing = None;
        let mut absolute_divergence = None;
        for _ in 0..iterations {
            let partition = cells(claim, &radius).ok_or(ConvergenceUnknown::UnsupportedBounds)?;
            let mut pieces = Vec::with_capacity(partition.len());
            let mut divergence: Option<(usize, Estimate, bool)> = None;
            let mut all_absolute = true;
            for (index, cell) in partition.iter().enumerate() {
                let piece = match self.prove_piece(claim, cell) {
                    | Ok(piece) => piece,
                    | Err(why) => {
                        if matches!(why, ConvergenceUnknown::Core(_)) {
                            core_missing = Some(why);
                        }
                        all_absolute = false;
                        continue;
                    },
                };
                if matches!(&piece,Piece::Estimated(estimate) if !estimated_absolute(estimate,cell,claim,&absolute))
                {
                    all_absolute = false;
                }
                if let Piece::Estimated(estimate) = &piece
                    && let Some(lower) = &estimate.lower
                {
                    let test = tails::diverges(lower, cell, &claim.measures, &absolute);
                    if test.absolute {
                        let ordinary = ordinary_divergence(claim, cell, &signed, estimate, test);
                        if divergence
                            .as_ref()
                            .is_none_or(|(_, _, stronger)| ordinary && !stronger)
                        {
                            divergence = Some((index, estimate.as_ref().clone(), ordinary));
                        }
                    }
                }
                pieces.push(piece);
            }
            if all_absolute && pieces.len() == partition.len() {
                return Ok(Evidence::Cover { radius, pieces });
            }
            if let Some((cell, witness, ordinary_sign)) = divergence {
                let ordinary = ordinary_sign && pieces.len() == partition.len();
                let coverage = if ordinary {
                    pieces
                } else {
                    Vec::new()
                };
                let evidence = Evidence::Divergence {
                    radius: radius.clone(),
                    cell,
                    witness,
                    ordinary,
                    coverage,
                };
                if ordinary || !ordinary_sign {
                    return Ok(evidence);
                }
                // A definite-sign tail is already enough for absolute
                // divergence. Try to prove the remaining finite core too
                // before making the stronger ordinary conclusion.
                absolute_divergence = Some(evidence);
            }
            radius *= Rational::from_integer(2.into());
        }
        absolute_divergence
            .ok_or_else(|| core_missing.unwrap_or(ConvergenceUnknown::TailComparison))
    }

    fn prove_core(
        &self,
        claim: &ConvergenceClaim,
        axes: &[BoxAxis],
    ) -> Result<CoreProof, ConvergenceUnknown> {
        let prove = |property| {
            match self.decide_regularity(Arc::clone(&claim.expression), axes, property) {
                | RegularityDecision::Proven(proof) => Ok(proof),
                | RegularityDecision::Missing(reason) => Err(ConvergenceUnknown::Core(reason)),
            }
        };
        Ok(CoreProof {
            continuous: prove(Regularity::Continuous)?,
            bounded: prove(Regularity::UniformlyBounded)?,
        })
    }

    fn prove_piece(
        &self,
        claim: &ConvergenceClaim,
        parts: &[Part],
    ) -> Result<Piece, ConvergenceUnknown> {
        if empty_cell(parts, &claim.measures) {
            return Ok(Piece::Empty);
        }
        if let Some(estimate) = estimate::estimate(&claim.expression, parts) {
            return Ok(Piece::Estimated(Box::new(estimate)));
        }
        let box_axes: Vec<_> = parts
            .iter()
            .map(Part::finite_axis)
            .collect::<Option<_>>()
            .ok_or(ConvergenceUnknown::TailComparison)?;
        self.prove_core(claim, &box_axes)
            .map(|p| Piece::Core(Box::new(p)))
    }

    fn check_convergence_using(
        &self,
        claim: &ConvergenceClaim,
        proof: &ConvergenceCertificate,
        replay: &mut Replay<'_>,
    ) -> bool {
        self.check_convergence_with_policy(claim, proof, false, replay)
    }

    fn check_convergence_with_policy(
        &self,
        claim: &ConvergenceClaim,
        proof: &ConvergenceCertificate,
        improper: bool,
        replay: &mut Replay<'_>,
    ) -> bool {
        if claim != &proof.claim || validate(self, claim).is_err() {
            return false;
        }
        replay.real_inputs(|names| names.extend(claim.outer_symbols.iter().cloned()));
        if let Evidence::Compact(core) = &proof.evidence {
            return compact_axes(&claim.axes) && self.check_core(claim, &claim.axes, core, replay);
        }
        let Some(signed) = ratios(claim, false) else {
            return false;
        };
        let absolute: Vec<_> = signed.iter().map(Signed::abs).collect();
        match &proof.evidence {
            | Evidence::Separable(proof) => improper && proof.check(self, claim, replay),
            | Evidence::Hyperplane(proof) => improper && proof.check(self, claim, replay),
            | Evidence::Interior { proof, conclusion } => {
                permits_interior(claim, improper)
                    && proof.conclusion() == Some(*conclusion)
                    && proof.check(self, claim, replay)
            },
            | Evidence::Compact(_) => false,
            | Evidence::Endpoints { pieces, conclusion } => {
                let Some(cells) = endpoints::split(claim) else {
                    return false;
                };
                cells.len() == pieces.len()
                    && *conclusion == endpoints::conclusion(pieces)
                    && cells.iter().zip(pieces).all(|(cell, piece)| {
                        !matches!(piece.evidence, Evidence::Endpoints { .. })
                            && self.check_convergence_using(&cell.claim, piece, replay)
                    })
            },
            | Evidence::Oscillatory {
                radius,
                pieces,
                conclusion,
            } => {
                if claim.axes.len() != 1 || compact_axes(&claim.axes) {
                    return false;
                }
                let Some(partition) = cells(claim, radius) else {
                    return false;
                };
                let Some(signed_ratio) = signed.first() else {
                    return false;
                };
                partition.len() == pieces.len()
                    && pieces
                        .iter()
                        .any(|piece| matches!(piece, OscillatoryPiece::Tail(_)))
                    && *conclusion == oscillatory_conclusion(pieces)
                    && partition.iter().zip(pieces).all(|(cell, piece)| {
                        match piece {
                            | OscillatoryPiece::Absolute(proof) => {
                                self.check_piece(claim, cell, proof, replay)
                                    && piece_absolute(proof, cell, claim, &absolute)
                            },
                            | OscillatoryPiece::Tail(proof) => {
                                cell.first()
                                    .and_then(|part| {
                                        oscillation::compare(claim, part, signed_ratio)
                                    })
                                    .as_ref()
                                    == Some(proof)
                            },
                        }
                    })
            },
            | Evidence::Cover { radius, pieces } => {
                let Some(partition) = cells(claim, radius) else {
                    return false;
                };
                pieces.len() == partition.len()
                    && pieces.iter().zip(&partition).all(|(piece, cell)| {
                        self.check_piece(claim, cell, piece, replay)
                            && match piece {
                                | Piece::Estimated(estimate) => {
                                    estimated_absolute(estimate, cell, claim, &absolute)
                                },
                                | _ => true,
                            }
                    })
            },
            | Evidence::Divergence {
                radius,
                cell,
                witness,
                ordinary,
                coverage,
            } => {
                let Some(partition) = cells(claim, radius) else {
                    return false;
                };
                let Some(parts) = partition.get(*cell) else {
                    return false;
                };
                if empty_cell(parts, &claim.measures)
                    || estimate::estimate(&claim.expression, parts).as_ref() != Some(witness)
                {
                    return false;
                }
                let Some(lower) = &witness.lower else {
                    return false;
                };
                let comparison = tails::diverges(lower, parts, &claim.measures, &absolute);
                if !comparison.absolute {
                    return false;
                }
                if !*ordinary {
                    return coverage.is_empty();
                }
                ordinary_divergence(claim, parts, &signed, witness, comparison)
                    && coverage.len() == partition.len()
                    && coverage
                        .iter()
                        .zip(&partition)
                        .all(|(proof, cell)| self.check_piece(claim, cell, proof, replay))
            },
        }
    }

    fn check_core(
        &self,
        claim: &ConvergenceClaim,
        axes: &[BoxAxis],
        proof: &CoreProof,
        replay: &mut Replay<'_>,
    ) -> bool {
        replay.regularity(
            self,
            &claim.expression,
            axes,
            Regularity::Continuous,
            &proof.continuous,
        ) && replay.regularity(
            self,
            &claim.expression,
            axes,
            Regularity::UniformlyBounded,
            &proof.bounded,
        )
    }

    fn check_piece(
        &self,
        claim: &ConvergenceClaim,
        parts: &[Part],
        proof: &Piece,
        replay: &mut Replay<'_>,
    ) -> bool {
        match proof {
            | Piece::Empty => empty_cell(parts, &claim.measures),
            | Piece::Estimated(estimate) => {
                estimate::estimate(&claim.expression, parts).as_ref() == Some(estimate.as_ref())
            },
            | Piece::Core(core) => {
                let Some(axes) = parts
                    .iter()
                    .map(Part::finite_axis)
                    .collect::<Option<Vec<_>>>()
                else {
                    return false;
                };
                self.check_core(claim, &axes, core, replay)
            },
        }
    }
}

const fn permits_interior(
    claim: &ConvergenceClaim,
    improper: bool,
) -> bool {
    claim.axes.len() == 1
        && match claim.measures.as_slice() {
            | [ConvergenceMeasure::Lebesgue] => improper,
            | [ConvergenceMeasure::Counting] => true,
            | _ => false,
        }
}

fn validate(
    context: &Context,
    claim: &ConvergenceClaim,
) -> Result<(), ConvergenceUnknown> {
    let n = claim.axes.len();
    if n == 0 || n > MAX_AXES || claim.measures.len() != n || ratios(claim, false).is_none() {
        return Err(ConvergenceUnknown::UnsupportedForm);
    }
    let mut pending = vec![(claim.expression.as_ref(), 0usize)];
    let mut remaining = MAX_NODES;
    while let Some((node, depth)) = pending.pop() {
        if remaining == 0 || depth > MAX_DEPTH {
            return Err(ConvergenceUnknown::UnsupportedForm);
        }
        remaining -= 1;
        match node {
            | AnalyticExpr::Coordinate(slot) if *slot >= n => {
                return Err(ConvergenceUnknown::UnsupportedForm);
            },
            | AnalyticExpr::Rational(r) if r.denom() <= &0.into() => {
                return Err(ConvergenceUnknown::UnsupportedForm);
            },
            | AnalyticExpr::Free(name) if !context.declares_real(name) => {
                return Err(ConvergenceUnknown::RealScalar(Arc::clone(name)));
            },
            | AnalyticExpr::Primitive(operator, args) => {
                let arity = match operator {
                    | Op::Add | Op::Multiply => None,
                    | Op::Divide | Op::Subtract => Some(2),
                    | _ => Some(1),
                };
                if arity.is_some_and(|expected| args.len() != expected) {
                    return Err(ConvergenceUnknown::UnsupportedForm);
                }
                pending.extend(args.iter().map(|arg| (arg.as_ref(), depth + 1)));
            },
            | AnalyticExpr::BinaryFunction(_, args) => {
                pending.extend(args.iter().map(|arg| (arg.as_ref(), depth + 1)));
            },
            | _ => {},
        }
    }
    if let Some(name) = claim
        .outer_symbols
        .iter()
        .find(|symbol| !context.declares_real(symbol))
    {
        return Err(ConvergenceUnknown::RealScalar(Arc::clone(name)));
    }
    Ok(())
}

/// A uniform exact magnitude bound on the finite coordinates used by an
/// endpoint. Other axes do not enter the term's lexical scope.
pub fn bounded_measure_coordinate(
    expression: &AnalyticExpr,
    axes: &[BoxAxis],
) -> Option<Rational> {
    let mut used = BTreeSet::new();
    estimate::slots(expression, &mut used);
    let all: Vec<_> = axes
        .iter()
        .enumerate()
        .map(|(slot, axis)| {
            if !used.contains(&slot) {
                return Some(Part::Core {
                    lower: Rational::zero(),
                    upper: Rational::zero(),
                    lower_closed: true,
                    upper_closed: true,
                });
            }
            let (lo, lo_closed) = numeric(axis.lower.as_ref()?)?;
            let (hi, hi_closed) = numeric(axis.upper.as_ref()?)?;
            Some(Part::Core {
                lower: lo.clone(),
                upper: hi.clone(),
                lower_closed: lo_closed,
                upper_closed: hi_closed,
            })
        })
        .collect::<Option<_>>()?;
    estimate::bounded_borel_on(expression, &all)
}

fn ratios(
    claim: &ConvergenceClaim,
    absolute: bool,
) -> Option<Vec<Rational>> {
    let mut seen = BTreeSet::new();
    let mut ratios = vec![Rational::one(); claim.axes.len()];
    for factor in &claim.geometric_factors {
        if !seen.insert(factor.coordinate)
            || claim.measures.get(factor.coordinate) != Some(&ConvergenceMeasure::Counting)
            || factor.ratio.denom() <= &0.into()
            || factor.ratio.is_zero()
        {
            return None;
        }
        *ratios.get_mut(factor.coordinate)? = if absolute {
            factor.ratio.abs()
        } else {
            factor.ratio.clone()
        };
    }
    Some(ratios)
}

fn compact_axes(axes: &[BoxAxis]) -> bool {
    axes.iter()
        .all(|axis| axis.lower.is_some() && axis.upper.is_some())
}

fn numeric(endpoint: &BoxEndpoint) -> Option<(&Rational, bool)> {
    let (form, closed) = match endpoint {
        | BoxEndpoint::Closed(form) => (form, true),
        | BoxEndpoint::Open(form) => (form, false),
    };
    let value = form.constant_value()?;
    (value.denom() > &0.into()).then_some((value, closed))
}

fn initial_radius(axes: &[BoxAxis]) -> Option<Rational> {
    let mut start = Rational::one();
    for endpoint in axes
        .iter()
        .flat_map(|axis| [axis.lower.as_ref(), axis.upper.as_ref()])
        .flatten()
    {
        let (value, _) = numeric(endpoint)?;
        start = start.max(value.abs().ceil() + Rational::one());
    }
    Some(start)
}

fn cells(
    claim: &ConvergenceClaim,
    radius: &Rational,
) -> Option<Vec<Vec<Part>>> {
    if radius < &initial_radius(&claim.axes)? {
        return None;
    }
    let mut result = vec![Vec::new()];
    let negative = -radius;
    for (axis, measure) in claim.axes.iter().zip(&claim.measures) {
        let mut parts = Vec::new();
        let (lower, lower_closed) = if let Some(value) = &axis.lower {
            numeric(value)?
        } else {
            parts.push(Part::Tail {
                negative: true,
                start: radius.clone(),
            });
            (&negative, true)
        };
        let (upper, upper_closed) = if let Some(value) = &axis.upper {
            numeric(value)?
        } else {
            (radius, true)
        };
        let mut core = Part::Core {
            lower: lower.clone(),
            upper: upper.clone(),
            lower_closed,
            upper_closed,
        };
        if *measure == ConvergenceMeasure::Counting {
            let (lo, hi) = tails::integer_range(&core)?;
            // Every included integer lies in this exact closed hull. This
            // removes excluded nonintegral/open endpoints from domain checks.
            core = Part::Core {
                lower: Rational::from_integer(lo),
                upper: Rational::from_integer(hi),
                lower_closed: true,
                upper_closed: true,
            };
        }
        parts.push(core);
        if axis.upper.is_none() {
            parts.push(Part::Tail {
                negative: false,
                start: radius.clone(),
            });
        }
        result = result
            .into_iter()
            .flat_map(|prefix| {
                parts.iter().map(move |part| {
                    let mut cell = prefix.clone();
                    cell.push(part.clone());
                    cell
                })
            })
            .collect();
    }
    Some(result)
}

fn empty_cell(
    parts: &[Part],
    measures: &[ConvergenceMeasure],
) -> bool {
    parts.iter().zip(measures).any(|(part, measure)| {
        match (part, measure) {
            | (
                Part::Core {
                    lower,
                    upper,
                    lower_closed,
                    upper_closed,
                },
                ConvergenceMeasure::Lebesgue,
            ) => lower > upper || lower == upper && (!lower_closed || !upper_closed),
            | (Part::Core { .. }, ConvergenceMeasure::Counting) => {
                tails::core_measure(part, *measure).is_some_and(|value| value.is_zero())
            },
            | (Part::Tail { .. }, _) => false,
        }
    })
}

fn oscillatory_conclusion(pieces: &[OscillatoryPiece]) -> ConvergenceConclusion {
    if pieces.iter().any(|piece| matches!(piece, OscillatoryPiece::Tail(OscillatoryComparison::Divergent))) {
        ConvergenceConclusion::Divergent
    } else if pieces.iter().any(|piece|
        matches!(piece, OscillatoryPiece::Tail(OscillatoryComparison::Convergent(tail)) if tail.not_absolute)) {
        ConvergenceConclusion::Conditional
    } else {
        ConvergenceConclusion::Convergent
    }
}

fn piece_absolute(
    piece: &Piece,
    parts: &[Part],
    claim: &ConvergenceClaim,
    geometric: &[Rational],
) -> bool {
    match piece {
        | Piece::Estimated(estimate) => estimated_absolute(estimate, parts, claim, geometric),
        | Piece::Core(_) | Piece::Empty => true,
    }
}

fn estimated_absolute(
    estimate: &Estimate,
    parts: &[Part],
    claim: &ConvergenceClaim,
    geometric: &[Rational],
) -> bool {
    parts.iter().all(|part| matches!(part, Part::Core { .. }))
        || estimate.upper.as_ref().is_some_and(|terms| {
            terms.iter().all(|term| {
                tails::integrate(term, parts, &claim.measures, geometric, None).is_some()
            })
        })
}

fn ordinary_divergence(
    claim: &ConvergenceClaim,
    parts: &[Part],
    signed: &[Rational],
    estimate: &Estimate,
    comparison: tails::Divergence,
) -> bool {
    if claim.axes.len() != 1 || !matches!(parts.first(), Some(Part::Tail { .. })) {
        return false;
    }
    if comparison.nonzero_term_limit {
        return true;
    }
    !signed[0].is_negative() && matches!(estimate.sign, Sign::Nonnegative | Sign::Nonpositive)
}

fn covered_bound(
    pieces: &[Piece],
    cells: &[Vec<Part>],
    claim: &ConvergenceClaim,
    geometric: &[Rational],
    cut: Option<(usize, &Rational)>,
) -> Option<Rational> {
    if pieces.len() != cells.len() {
        return None;
    }
    let mut total = Rational::zero();
    for (proof, cell) in pieces.iter().zip(cells) {
        if cut.is_some_and(|(slot, _)| !matches!(cell.get(slot), Some(Part::Tail { .. }))) {
            continue;
        }
        match proof {
            | Piece::Empty => {},
            | Piece::Core(_) => return None,
            | Piece::Estimated(estimate) => {
                for term in estimate.upper.as_deref()? {
                    total += tails::integrate(term, cell, &claim.measures, geometric, cut)?;
                }
            },
        }
    }
    Some(total)
}
