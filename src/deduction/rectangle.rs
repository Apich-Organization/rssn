//! Fubini for two finite, independently bounded real coordinates.

use std::collections::BTreeSet;
use std::sync::Arc;

use super::AnalyticExpr;
use super::BoxAxis;
use super::BoxEndpoint;
use super::Context;
use super::ProofSupport;
use super::RealForm;
use super::Regularity;
use super::RegularityCertificate;
use super::RegularityDecision;
use super::RegularityRequirement;
use super::support::Replay;

/// A rectangular repeated integral. The integrand's slots are the inner
/// and outer coordinates, respectively. All endpoints are held fixed.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RectangularIntegral {
    /// Integrand over the two abstract coordinates.
    pub integrand: Arc<AnalyticExpr>,
    /// The two oriented intervals, in integrand slot order.
    pub bounds: [[RealForm; 2]; 2],
    /// Real declarations in the source endpoints, including names removed
    /// by exact arithmetic during lowering.
    pub endpoint_symbols: BTreeSet<Arc<str>>,
}

/// A replayable instance of Fubini on a compact rectangle.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RectangularInterchange {
    claim: RectangularIntegral,
    continuity: [RegularityCertificate; 4],
}

impl RectangularInterchange {
    /// The precise integrand and intervals justified by this certificate.
    #[must_use]
    pub const fn claim(&self) -> &RectangularIntegral {
        &self.claim
    }
}

/// Result of checking whether the integration order can change.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum RectangularInterchangeDecision {
    /// The input is not a supported repeated integral with two distinct
    /// bound coordinates and an exact-real integrand.
    UnsupportedForm,
    /// An endpoint is outside the exact-real expression language.
    UnsupportedBounds,
    /// An inner endpoint depends on the outer integration coordinate.
    DependentBounds,
    /// The endpoint domain or integrand continuity is still unproved.
    Missing(RegularityRequirement),
    /// The rectangle admits either order under the current premises.
    Proven(Box<RectangularInterchange>),
}

impl RectangularIntegral {
    fn missing_real(
        &self,
        context: &Context,
    ) -> Option<RegularityRequirement> {
        let mut names = self.endpoint_symbols.clone();
        for endpoint in self.bounds.iter().flatten() {
            endpoint.collect_symbols(&mut names);
        }
        names
            .into_iter()
            .find(|name| !context.declares_real(name))
            .map(RegularityRequirement::RealScalar)
    }

    fn rectangles(&self) -> [[BoxAxis; 2]; 4] {
        let axis = |slot: usize, flip: usize| {
            BoxAxis {
                lower: Some(BoxEndpoint::Closed(self.bounds[slot][flip].clone())),
                upper: Some(BoxEndpoint::Closed(self.bounds[slot][1 - flip].clone())),
            }
        };
        // Include both endpoint orders without adding an ordering obligation
        // to the caller. A reversed box is empty and its checks are vacuous.
        std::array::from_fn(|mask| [axis(0, mask & 1), axis(1, mask >> 1)])
    }
}

impl Context {
    /// Prove continuity on the entire rectangle for every orientation.
    #[must_use]
    pub fn decide_rectangular_interchange(
        &self,
        claim: RectangularIntegral,
    ) -> RectangularInterchangeDecision {
        use RectangularInterchangeDecision as Decision;

        if let Some(requirement) = claim.missing_real(self) {
            return Decision::Missing(requirement);
        }
        let mut continuity = Vec::with_capacity(4);
        for axes in claim.rectangles() {
            match self.decide_regularity(
                Arc::clone(&claim.integrand),
                &axes,
                Regularity::Continuous,
            ) {
                | RegularityDecision::Proven(proof) => continuity.push(proof),
                | RegularityDecision::Missing(requirement) => {
                    return Decision::Missing(requirement);
                },
            }
        }
        let Ok(continuity) = continuity.try_into() else {
            unreachable!("four orientations for a rectangle");
        };
        Decision::Proven(Box::new(RectangularInterchange { claim, continuity }))
    }

    /// Replay Fubini's continuity and domain obligations independently of
    /// the evaluator, the e-graph and the original proof search.
    #[must_use]
    pub fn check_rectangular_interchange(
        &self,
        claim: &RectangularIntegral,
        proof: &RectangularInterchange,
    ) -> bool {
        self.check_rectangular_interchange_using(claim, proof, &mut Replay::Fast)
    }

    /// Replay rectangular Fubini and report its external finite inputs and
    /// continuity premises in both endpoint orientations.
    #[must_use]
    pub fn check_rectangular_interchange_with_support(
        &self,
        claim: &RectangularIntegral,
        proof: &RectangularInterchange,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_rectangular_interchange_using(claim, proof, replay))
    }

    fn check_rectangular_interchange_using(
        &self,
        claim: &RectangularIntegral,
        proof: &RectangularInterchange,
        replay: &mut Replay<'_>,
    ) -> bool {
        if claim != &proof.claim || claim.missing_real(self).is_some() {
            return false;
        }
        replay.real_inputs(|names| {
            names.extend(claim.endpoint_symbols.iter().cloned());
            for endpoint in claim.bounds.iter().flatten() {
                endpoint.collect_symbols(names);
            }
        });
        claim
            .rectangles()
            .iter()
            .zip(&proof.continuity)
            .all(|(axes, evidence)| {
                replay.regularity(
                    self,
                    &claim.integrand,
                    axes,
                    Regularity::Continuous,
                    evidence,
                )
            })
    }
}
