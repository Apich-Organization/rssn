//! Absolute integration on a finite product with one affine null exception.

mod arrangement;
mod chart;
mod normal_crossing;
mod polynomial;
mod power;
mod union;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::AnalyticExpr;
use super::Arc;
use super::Context;
use super::ConvergenceClaim;
use super::ConvergenceMeasure;
use super::Part;
use super::Rational;
use super::Regularity;
use super::RegularityCertificate;
use super::RegularityDecision;
use super::Replay;
use super::cells;
use super::compact_axes;
use super::estimate;
use super::initial_radius;
use super::ratios;
use super::tails;
pub use chart::JointNullSetCertificate;
pub use chart::NullChart;
pub use normal_crossing::PolynomialChart;
use power::AffineForm;
use power::Event;
pub(super) use union::JointSingularProof;

/// The exact equation of an exceptional hyperplane and a Lebesgue
/// coordinate transverse to it. Its coefficients are in lexical slot order.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct AffineNullHyperplane {
    affine: AffineForm,
    order: Rational,
    transverse: usize,
}

impl AffineNullHyperplane {
    /// Coefficients of the equation `offset + sum(a_i x_i) = 0`.
    #[must_use]
    pub fn coefficients(&self) -> &[Rational] {
        &self.affine.coefficients
    }

    /// Constant part of the normalized affine equation.
    #[must_use]
    pub const fn offset(&self) -> &Rational {
        &self.affine.offset
    }

    /// Verified local exponent of the normal affine form.
    #[must_use]
    pub const fn order(&self) -> &Rational {
        &self.order
    }

    /// A Lebesgue slot with a nonzero coefficient. Holding all other slots
    /// fixed, the exceptional set in this slot is empty or a singleton.
    #[must_use]
    pub const fn transverse_coordinate(&self) -> usize {
        self.transverse
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct HyperplaneProof {
    chart: NullChart,
    affine_hyperplane: Option<AffineNullHyperplane>,
    order: Rational,
    magnitude_multiplier: Rational,
    amplitude: AmplitudeProof,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum AmplitudeProof {
    Numerical(Rational),
    Regularity {
        measurable: RegularityCertificate,
        bounded: RegularityCertificate,
    },
}

struct Comparison {
    chart: NullChart,
    affine_hyperplane: Option<AffineNullHyperplane>,
    order: Rational,
    magnitude_multiplier: Rational,
    amplitude: Arc<AnalyticExpr>,
}

fn comparison(claim: &ConvergenceClaim) -> Option<Comparison> {
    let n = claim.axes.len();
    if !(2..=super::MAX_AXES).contains(&n)
        || claim.measures.len() != n
        || !compact_axes(&claim.axes)
    {
        return None;
    }
    let (shape, amplitude) = power::split(&claim.expression, n)?;
    if shape.order <= -Rational::one() {
        return None;
    }
    let level = match &shape.event {
        | Event::Affine(affine) => chart::affine_level(affine),
        | Event::Polynomial(level) => Arc::clone(level),
    };
    let chart = chart::select(claim, level)?;
    let affine_hyperplane = match shape.event {
        | Event::Affine(affine) => {
            Some(AffineNullHyperplane {
                affine,
                order: shape.order.clone(),
                transverse: chart.transverse_coordinate(),
            })
        },
        | Event::Polynomial(_) => None,
    };
    Some(Comparison {
        chart,
        affine_hyperplane,
        order: shape.order,
        magnitude_multiplier: shape.upper,
        amplitude,
    })
}

impl HyperplaneProof {
    pub(super) fn derive(
        context: &Context,
        claim: &ConvergenceClaim,
    ) -> Option<Self> {
        let comparison = comparison(claim)?;
        let amplitude = AmplitudeProof::derive(context, claim, &comparison.amplitude)?;
        Some(Self {
            chart: comparison.chart,
            affine_hyperplane: comparison.affine_hyperplane,
            order: comparison.order,
            magnitude_multiplier: comparison.magnitude_multiplier,
            amplitude,
        })
    }

    pub(super) fn check(
        &self,
        context: &Context,
        claim: &ConvergenceClaim,
        replay: &mut Replay<'_>,
    ) -> bool {
        let Some(expected) = comparison(claim) else {
            return false;
        };
        if self.chart != expected.chart
            || self.affine_hyperplane != expected.affine_hyperplane
            || self.order != expected.order
            || self.magnitude_multiplier != expected.magnitude_multiplier
        {
            return false;
        }
        self.amplitude
            .check(context, claim, &expected.amplitude, replay)
    }

    pub(super) const fn hyperplane(&self) -> Option<&AffineNullHyperplane> {
        self.affine_hyperplane.as_ref()
    }

    pub(super) const fn chart(&self) -> &NullChart {
        &self.chart
    }

    /// After t=L(x), at every fixed choice of the other coordinates, the
    /// integral over |t|<=epsilon is bounded by the symmetric two-sided
    /// power integral divided by the transverse Jacobian.
    pub(super) fn section_bound(
        &self,
        claim: &ConvergenceClaim,
        axis: usize,
        epsilon: &Rational,
    ) -> Option<Rational> {
        if epsilon.denom() <= &0.into()
            || epsilon.is_negative()
            || claim.measures.get(axis) != Some(&ConvergenceMeasure::Lebesgue)
        {
            return None;
        }
        let jacobian = chart::transverse_lower(claim, self.chart.level(), axis)?;
        let exponent = &self.order + Rational::one();
        let bound = q(2) * positive_power_upper(epsilon, &exponent)? / (jacobian * exponent);
        Some(bound * self.numerical_multiplier()?)
    }

    pub(super) fn tube_bound(
        &self,
        claim: &ConvergenceClaim,
        epsilon: &Rational,
    ) -> Option<Rational> {
        let transverse = self.chart.transverse_coordinate();
        let mass = self.outer_mass(claim, transverse)?;
        Some(mass * self.section_bound(claim, transverse, epsilon)?)
    }

    pub(super) fn quantitative_bound(
        &self,
        claim: &ConvergenceClaim,
    ) -> Option<Rational> {
        let parts = finite_parts(claim)?;
        let transverse = self.chart.transverse_coordinate();
        let length = tails::core_measure(parts.get(transverse)?, ConvergenceMeasure::Lebesgue)?;
        if length.is_zero() {
            return Some(Rational::zero());
        }
        let mass = self.outer_mass(claim, transverse)?;
        if mass.is_zero() {
            return Some(Rational::zero());
        }
        let order = &self.order;
        let bound = if order.is_negative() {
            let jacobian = self.chart.jacobian_lower();
            let exponent = order + Rational::one();
            // Away from |L|<1 the integrand's power is bounded by 1.
            let coarse = &length + q(2) / (jacobian * &exponent);
            let span = jacobian * length;
            // On either side of zero the integral over a translated
            // subinterval is bounded by starting that subinterval at zero.
            positive_power_upper(&span, &exponent).map_or_else(
                || coarse.clone(),
                |power| coarse.clone().min(q(2) * power / (jacobian * exponent)),
            )
        } else {
            length * positive_power_upper(&self.level_magnitude(&parts)?, order)?
        };
        Some(mass * bound * self.numerical_multiplier()?)
    }

    fn level_magnitude(
        &self,
        parts: &[Part],
    ) -> Option<Rational> {
        if let Some(hyperplane) = &self.affine_hyperplane {
            let mut max = hyperplane.offset().abs();
            for (part, coefficient) in parts.iter().zip(hyperplane.coefficients()) {
                let Part::Core { lower, upper, .. } = part else {
                    return None;
                };
                max += coefficient.abs() * lower.abs().max(upper.abs());
            }
            Some(max)
        } else {
            polynomial::magnitude_upper(self.chart.level(), parts)
        }
    }

    fn outer_mass(
        &self,
        claim: &ConvergenceClaim,
        transverse: usize,
    ) -> Option<Rational> {
        let parts = finite_parts(claim)?;
        let weights = ratios(claim, true)?;
        parts
            .iter()
            .zip(&claim.measures)
            .zip(&weights)
            .enumerate()
            .filter(|(index, _)| *index != transverse)
            .map(|(_, ((part, measure), weight))| tails::core_weight(part, *measure, weight))
            .product()
    }

    fn numerical_multiplier(&self) -> Option<Rational> {
        let AmplitudeProof::Numerical(bound) = &self.amplitude else {
            return None;
        };
        Some(bound * &self.magnitude_multiplier)
    }
}

impl AmplitudeProof {
    fn derive(
        context: &Context,
        claim: &ConvergenceClaim,
        source: &Arc<AnalyticExpr>,
    ) -> Option<Self> {
        if let Some(bound) = numeric_amplitude(claim, source) {
            return Some(Self::Numerical(bound));
        }
        let verify = |property| {
            match context.decide_regularity(Arc::clone(source), &claim.axes, property) {
                | RegularityDecision::Proven(proof) => Some(proof),
                | RegularityDecision::Missing(_) => None,
            }
        };
        Some(Self::Regularity {
            measurable: verify(Regularity::Measurable)?,
            bounded: verify(Regularity::UniformlyBounded)?,
        })
    }

    fn check(
        &self,
        context: &Context,
        claim: &ConvergenceClaim,
        source: &AnalyticExpr,
        replay: &mut Replay<'_>,
    ) -> bool {
        match self {
            | Self::Numerical(bound) => numeric_amplitude(claim, source).as_ref() == Some(bound),
            | Self::Regularity { measurable, bounded } => {
                replay.regularity(
                    context,
                    source,
                    &claim.axes,
                    Regularity::Measurable,
                    measurable,
                ) && replay.regularity(
                    context,
                    source,
                    &claim.axes,
                    Regularity::UniformlyBounded,
                    bounded,
                )
            },
        }
    }

    fn bound(&self) -> Option<&Rational> {
        let Self::Numerical(bound) = self else {
            return None;
        };
        Some(bound)
    }
}

fn finite_parts(claim: &ConvergenceClaim) -> Option<Vec<Part>> {
    let [parts]: [Vec<Part>; 1] = cells(claim, &initial_radius(&claim.axes)?)?
        .try_into()
        .ok()?;
    Some(parts)
}

fn numeric_amplitude(
    claim: &ConvergenceClaim,
    amplitude: &AnalyticExpr,
) -> Option<Rational> {
    estimate::bounded_borel_on(amplitude, &finite_parts(claim)?)
}

fn positive_power_upper(
    value: &Rational,
    power: &Rational,
) -> Option<Rational> {
    if power.is_zero() {
        return Some(Rational::one());
    }
    if !power.is_positive() || value.is_negative() {
        return None;
    }
    if value.is_zero() {
        return Some(Rational::zero());
    }
    if value < &Rational::one() {
        tails::power_upper(&value.recip(), &(-power))
    } else {
        tails::power_upper(value, power)
    }
}

fn q(n: i32) -> Rational {
    Rational::from_integer(n.into())
}
