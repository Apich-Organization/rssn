//! Checked instances of analytic theorems with explicit hypotheses.

use std::collections::BTreeSet;
use std::sync::Arc;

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
use super::support::Replay;

/// The derivative of the integral of a binary scalar function over a fixed
/// finite interval. The parameter is the first argument of the function.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct FixedIntervalDerivative {
    /// Identity of a real function of two real arguments.
    pub function: Arc<str>,
    /// Free differentiation variable.
    pub parameter: Arc<str>,
    /// Bound variable of integration.
    pub integration_variable: Arc<str>,
    /// Left endpoint.
    pub lower: RealForm,
    /// Right endpoint.
    pub upper: RealForm,
    /// Real declarations used when lowering the endpoints from concrete
    /// syntax, including symbols eliminated by exact arithmetic.
    pub endpoint_symbols: BTreeSet<Arc<str>>,
}

/// Instance of differentiation under an integral over a compact interval,
/// for a jointly continuously differentiable real integrand.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct IntegralInterchange(FixedIntervalDerivative, Certificate);

impl IntegralInterchange {
    /// The exact theorem instance checked by this certificate.
    #[must_use]
    pub const fn claim(&self) -> &FixedIntervalDerivative {
        &self.0
    }
}

/// Why a requested differentiation under a definite integral can or cannot
/// use the fixed-interval theorem.
#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(
    clippy::large_enum_variant,
    reason = "Preserve direct matching on the proven integral certificate in the public interchange API."
)]
pub enum IntegralInterchangeDecision {
    /// The request is outside the supported operator and binder pattern.
    UnsupportedForm,
    /// An endpoint is outside the exact-real expression language.
    UnsupportedBounds,
    /// The theorem requires additional hypotheses for this instance.
    Missing(Vec<InterchangeRequirement>),
    /// The checked theorem applies in the request's assumption context.
    Proven(IntegralInterchange),
}

/// A prerequisite that prevents applying the fixed-interval theorem.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum InterchangeRequirement {
    /// The differentiation and integration variables need distinct identities.
    DistinctVariables,
    /// The integrand needs a C1 hypothesis for this function.
    ContinuouslyDifferentiable(Arc<str>),
    /// A finite real declaration is required for this free scalar.
    RealScalar(Arc<str>),
    /// An endpoint depends on the differentiation variable.
    FixedBounds,
}

/// A fixed-interval derivative whose integrand is a composition.
///
/// The integrand's box slots are the varied parameter and integration
/// coordinate, in that order. The parameter names the point of differentiation.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ComposedIntegral {
    /// The concrete integrand, with both varied coordinates abstracted.
    pub integrand: Arc<AnalyticExpr>,
    /// The outer parameter which anchors the derivative.
    pub parameter: Arc<str>,
    /// Oriented left endpoint.
    pub lower: RealForm,
    /// Oriented right endpoint.
    pub upper: RealForm,
    /// Free inputs in the original endpoint expressions.
    pub endpoint_symbols: BTreeSet<Arc<str>>,
}

/// A verified open parameter neighborhood and regularity on its product
/// with the entire integration interval in each possible orientation.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct ComposedInterchange {
    claim: ComposedIntegral,
    neighborhood: BoxAxis,
    contains_anchor: Vec<Certificate>,
    regularity: [RegularityCertificate; 2],
}

impl ComposedInterchange {
    /// The exact theorem instance carried by the certificate.
    #[must_use]
    pub const fn claim(&self) -> &ComposedIntegral {
        &self.claim
    }
}

/// A requirement of the composed fixed-interval theorem.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ComposedInterchangeRequirement {
    /// A finite real declaration is needed for an endpoint or the anchor.
    RealScalar(Arc<str>),
    /// An endpoint depends on the varied parameter.
    FixedBounds,
    /// Establish the stated regularity on a full parameter neighborhood and
    /// on the whole closed range between the integral's endpoints.
    Integrand(RegularityRequirement),
}

/// Result of looking for a fixed-interval interchange on a composed term.
#[derive(Clone, Debug, Eq, PartialEq)]
pub enum ComposedInterchangeDecision {
    /// The operator, binder or arithmetic endpoint structure is unsupported.
    UnsupportedForm,
    /// One required premise is still outstanding.
    Missing(ComposedInterchangeRequirement),
    /// A certificate for a valid instance of the theorem.
    Proven(Box<ComposedInterchange>),
}

impl Context {
    /// Search for an open neighborhood of the anchor and replayable C1
    /// evidence on the entire integration interval.
    #[must_use]
    pub fn decide_composed_interchange(
        &self,
        claim: ComposedIntegral,
    ) -> ComposedInterchangeDecision {
        if let Some(missing) = claim.requirement(self) {
            return ComposedInterchangeDecision::Missing(missing);
        }
        let mut missing = RegularityRequirement::UnsupportedExpression;
        for neighborhood in claim.neighborhoods(self) {
            let Some(contains_anchor) = claim
                .anchor_goals(&neighborhood)
                .and_then(|goals| goals.iter().map(|goal| self.prove(goal)).collect())
            else {
                continue;
            };
            let evidence = claim.interval_boxes(&neighborhood).map(|axes| {
                self.decide_regularity(Arc::clone(&claim.integrand), &axes, Regularity::C1)
            });
            match evidence {
                | [
                    RegularityDecision::Proven(forward),
                    RegularityDecision::Proven(backward),
                ] => {
                    return ComposedInterchangeDecision::Proven(Box::new(ComposedInterchange {
                        claim,
                        neighborhood,
                        contains_anchor,
                        regularity: [forward, backward],
                    }));
                },
                | [RegularityDecision::Missing(requirement), _]
                | [_, RegularityDecision::Missing(requirement)] => missing = requirement,
            }
        }
        ComposedInterchangeDecision::Missing(ComposedInterchangeRequirement::Integrand(missing))
    }

    /// Verify the actual theorem instance and its domain obligations in this
    /// context. The search's neighborhood is only a witness.
    #[must_use]
    pub fn check_composed_interchange(
        &self,
        claim: &ComposedIntegral,
        proof: &ComposedInterchange,
    ) -> bool {
        self.check_composed_interchange_using(claim, proof, &mut Replay::Fast)
    }

    /// Replay the composed interchange and return the external support
    /// of its open neighborhood and integrand checks.
    #[must_use]
    pub fn check_composed_interchange_with_support(
        &self,
        claim: &ComposedIntegral,
        proof: &ComposedInterchange,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_composed_interchange_using(claim, proof, replay))
    }

    fn check_composed_interchange_using(
        &self,
        claim: &ComposedIntegral,
        proof: &ComposedInterchange,
        replay: &mut Replay<'_>,
    ) -> bool {
        if &proof.claim != claim || claim.requirement(self).is_some() {
            return false;
        }
        let Some(goals) = claim.anchor_goals(&proof.neighborhood) else {
            return false;
        };
        replay.real_inputs(|names| {
            names.insert(Arc::clone(&claim.parameter));
            names.extend(claim.endpoint_symbols.iter().cloned());
            claim.lower.collect_symbols(names);
            claim.upper.collect_symbols(names);
        });
        goals.len() == proof.contains_anchor.len()
            && goals
                .iter()
                .zip(&proof.contains_anchor)
                .all(|(goal, evidence)| replay.scalar(self, goal, evidence))
            && claim
                .interval_boxes(&proof.neighborhood)
                .iter()
                .zip(&proof.regularity)
                .all(|(axes, evidence)| {
                    replay.regularity(self, &claim.integrand, axes, Regularity::C1, evidence)
                })
    }

    /// Assume a binary real-valued function is jointly C1 on all of R².
    /// The caller must track the origin and scope of this hypothesis.
    #[must_use]
    pub fn with_c1_binary(
        mut self,
        function: impl Into<Arc<str>>,
    ) -> Self {
        self.decision_cache.clear();
        self.c1_binary.insert(function.into());
        self
    }

    /// Check the hypotheses for exchanging differentiation and a definite
    /// integral. A compact interval and a continuous partial derivative
    /// give a locally uniform integrable bound.
    #[must_use]
    pub fn prove_integral_interchange(
        &self,
        claim: &FixedIntervalDerivative,
    ) -> Option<IntegralInterchange> {
        let proof = IntegralInterchange(claim.clone(), self.prove_predicate(&claim.c1_goal())?);
        self.check_integral_interchange(claim, &proof)
            .then_some(proof)
    }

    pub(crate) fn decide_integral_interchange(
        &self,
        claim: impl std::borrow::Borrow<FixedIntervalDerivative>,
    ) -> IntegralInterchangeDecision {
        let claim = claim.borrow();
        self.prove_integral_interchange(claim).map_or_else(
            || IntegralInterchangeDecision::Missing(self.integral_interchange_requirements(claim)),
            IntegralInterchangeDecision::Proven,
        )
    }

    /// Replay the theorem instance against the currently active premises.
    #[must_use]
    pub fn check_integral_interchange(
        &self,
        claim: &FixedIntervalDerivative,
        certificate: &IntegralInterchange,
    ) -> bool {
        self.check_integral_interchange_using(claim, certificate, &mut Replay::Fast)
    }

    /// Replay the fixed-interval interchange and report its external
    /// analytic premise and finite input requirements.
    #[must_use]
    pub fn check_integral_interchange_with_support(
        &self,
        claim: &FixedIntervalDerivative,
        certificate: &IntegralInterchange,
    ) -> Option<ProofSupport> {
        Replay::collect(|replay| self.check_integral_interchange_using(claim, certificate, replay))
    }

    fn check_integral_interchange_using(
        &self,
        claim: &FixedIntervalDerivative,
        certificate: &IntegralInterchange,
        replay: &mut Replay<'_>,
    ) -> bool {
        if certificate.0 != *claim || !self.integral_structure_requirements(claim).is_empty() {
            return false;
        }
        replay.real_inputs(|names| {
            names.insert(Arc::clone(&claim.parameter));
            names.extend(claim.endpoint_symbols.iter().cloned());
            claim.lower.collect_symbols(names);
            claim.upper.collect_symbols(names);
        });
        replay.predicate(self, &claim.c1_goal(), &certificate.1)
    }

    /// Return the outstanding premises of the fixed-interval theorem. A
    /// variable limit needs a separate theorem with a boundary contribution.
    #[must_use]
    pub fn integral_interchange_requirements(
        &self,
        claim: &FixedIntervalDerivative,
    ) -> Vec<InterchangeRequirement> {
        let mut missing = self.integral_structure_requirements(claim);
        if self.prove_predicate(&claim.c1_goal()).is_none() {
            let position = usize::from(claim.parameter == claim.integration_variable);
            missing.insert(
                position,
                InterchangeRequirement::ContinuouslyDifferentiable(Arc::clone(&claim.function)),
            );
        }
        missing
    }

    fn integral_structure_requirements(
        &self,
        claim: &FixedIntervalDerivative,
    ) -> Vec<InterchangeRequirement> {
        let mut missing = Vec::new();
        if claim.parameter == claim.integration_variable {
            missing.push(InterchangeRequirement::DistinctVariables);
        }
        let mut free_symbols = BTreeSet::new();
        claim.lower.collect_symbols(&mut free_symbols);
        claim.upper.collect_symbols(&mut free_symbols);
        if free_symbols.contains(&claim.parameter) {
            missing.push(InterchangeRequirement::FixedBounds);
        }
        free_symbols.extend(claim.endpoint_symbols.iter().cloned());
        free_symbols.insert(Arc::clone(&claim.parameter));
        missing.extend(
            free_symbols
                .into_iter()
                .filter(|symbol| !self.declares_real(symbol))
                .map(InterchangeRequirement::RealScalar),
        );
        missing
    }
}

impl FixedIntervalDerivative {
    fn c1_goal(&self) -> Predicate {
        Predicate::Analytic(AnalyticPredicate::C1Binary(Arc::clone(&self.function)))
    }
}

impl ComposedIntegral {
    fn requirement(
        &self,
        context: &Context,
    ) -> Option<ComposedInterchangeRequirement> {
        let mut free = self.endpoint_symbols.clone();
        self.lower.collect_symbols(&mut free);
        self.upper.collect_symbols(&mut free);
        if free.contains(&self.parameter) {
            return Some(ComposedInterchangeRequirement::FixedBounds);
        }
        free.insert(Arc::clone(&self.parameter));
        free.into_iter()
            .find(|symbol| !context.declares_real(symbol))
            .map(ComposedInterchangeRequirement::RealScalar)
    }

    fn neighborhoods(
        &self,
        context: &Context,
    ) -> Vec<BoxAxis> {
        let mut candidates = BTreeSet::from([
            self.lower.clone(),
            self.upper.clone(),
            RealForm::constant(Rational::default()),
        ]);
        let anchor = super::Atom::Symbol(Arc::clone(&self.parameter));
        for assumption in &context.assumptions {
            if candidates.len() >= 6 {
                break;
            }
            let mut independent = assumption.form.clone();
            let Some(coefficient) = independent.coefficients.remove(&anchor) else {
                continue;
            };
            let mut names = BTreeSet::new();
            independent.collect_symbols(&mut names);
            if !names.contains(&self.parameter) {
                candidates.insert(independent.scale(&(-coefficient.recip())));
            }
        }
        let mut neighborhoods = vec![BoxAxis::default()];
        for bound in &candidates {
            neighborhoods.extend([
                BoxAxis {
                    lower: Some(BoxEndpoint::Open(bound.clone())),
                    upper: None,
                },
                BoxAxis {
                    lower: None,
                    upper: Some(BoxEndpoint::Open(bound.clone())),
                },
            ]);
        }
        for lower in &candidates {
            for upper in &candidates {
                if lower != upper {
                    neighborhoods.push(BoxAxis {
                        lower: Some(BoxEndpoint::Open(lower.clone())),
                        upper: Some(BoxEndpoint::Open(upper.clone())),
                    });
                }
            }
        }
        neighborhoods
    }

    fn anchor_goals(
        &self,
        neighborhood: &BoxAxis,
    ) -> Option<Vec<Comparison>> {
        let anchor = RealForm::symbol(Arc::clone(&self.parameter));
        let mut goals = Vec::new();
        for (lower, endpoint) in [(true, &neighborhood.lower), (false, &neighborhood.upper)] {
            match endpoint {
                | None => {},
                | Some(BoxEndpoint::Closed(_)) => return None,
                | Some(BoxEndpoint::Open(bound)) if lower => {
                    goals.push(Comparison::new(bound.clone(), Relation::Lt, &anchor));
                },
                | Some(BoxEndpoint::Open(bound)) => {
                    goals.push(Comparison::new(anchor.clone(), Relation::Lt, bound));
                },
            }
        }
        Some(goals)
    }

    fn interval_boxes(
        &self,
        neighborhood: &BoxAxis,
    ) -> [[BoxAxis; 2]; 2] {
        oriented_boxes(neighborhood, &self.lower, &self.upper)
    }
}

pub(super) fn oriented_boxes(
    leading_axis: &BoxAxis,
    lower: &RealForm,
    upper: &RealForm,
) -> [[BoxAxis; 2]; 2] {
    let integration_axis = |lower: &RealForm, upper: &RealForm| {
        BoxAxis {
            lower: Some(BoxEndpoint::Closed(lower.clone())),
            upper: Some(BoxEndpoint::Closed(upper.clone())),
        }
    };
    [
        [leading_axis.clone(), integration_axis(lower, upper)],
        [leading_axis.clone(), integration_axis(upper, lower)],
    ]
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deduction::Rational;

    #[test]
    fn checks_function_and_fixed_finite_interval_dependencies() {
        let context = Context::default()
            .with_real("x")
            .with_real("a")
            .with_c1_binary("f");
        let claim = FixedIntervalDerivative {
            function: Arc::from("f"),
            parameter: Arc::from("x"),
            integration_variable: Arc::from("t"),
            lower: RealForm::symbol("a"),
            upper: RealForm::constant(Rational::from_integer(1.into())),
            endpoint_symbols: BTreeSet::new(),
        };
        let proof = context
            .prove_integral_interchange(&claim)
            .expect("fixed compact interval");
        assert!(context.check_integral_interchange(&claim, &proof));
        assert!(
            !Context::default()
                .with_real("x")
                .with_real("a")
                .check_integral_interchange(&claim, &proof)
        );
        let moving = FixedIntervalDerivative {
            upper: RealForm::symbol("x"),
            ..claim
        };
        assert!(context.prove_integral_interchange(&moving).is_none());
    }
}
