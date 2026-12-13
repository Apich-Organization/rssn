//! A finite tube cover for products of real affine singularities.

mod linear;

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::Arc;
use super::super::Context;
use super::super::ConvergenceClaim;
use super::super::ConvergenceMeasure;
use super::super::Part;
use super::super::Rational;
use super::super::Replay;
use super::super::ratios;
use super::super::tails;
use super::AmplitudeProof;
use super::NullChart;
use super::chart;
use super::compact_axes;
use super::finite_parts;
use super::positive_power_upper;
use super::power;
use super::q;
use linear::Separation;
use linear::TransverseBasis;
use power::AffineForm;
use power::Event;
use power::Shape;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct ArrangementProof {
    shapes: Vec<Shape>,
    charts: Vec<NullChart>,
    cover: Cover,
    amplitude: AmplitudeProof,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct Cover {
    cutoff: Rational,
    total_order: Rational,
    integrability_power: Rational,
    masks: Vec<TubeMask>,
    bases: Vec<(usize, TransverseBasis)>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum TubeMask {
    Feasible {
        mask: usize,
        order: Rational,
        rank: usize,
    },
    Excluded {
        mask: usize,
        witness: Separation,
    },
}

struct Comparison {
    shapes: Vec<Shape>,
    charts: Vec<NullChart>,
    cover: Cover,
    amplitude: Arc<AnalyticExpr>,
}

fn comparison(claim: &ConvergenceClaim) -> Option<Comparison> {
    if !(2..=super::super::MAX_AXES).contains(&claim.axes.len())
        || !compact_axes(&claim.axes)
        || claim.axes.len() != claim.measures.len()
    {
        return None;
    }
    let (shapes, amplitude) = power::split_arrangement(&claim.expression, claim.axes.len())?;
    let forms = shapes
        .iter()
        .map(|shape| {
            match &shape.event {
                | Event::Affine(form) => Some(form),
                | Event::Polynomial(_) => None,
            }
        })
        .collect::<Option<Vec<_>>>()?;
    let charts = forms
        .iter()
        .map(|affine| chart::select(claim, chart::affine_level(affine)))
        .collect::<Option<_>>()?;
    let negative: Vec<_> = forms
        .iter()
        .zip(&shapes)
        .filter_map(|(&form, shape)| shape.order.is_negative().then_some((form, -&shape.order)))
        .collect();
    let transverse: Vec<_> = claim
        .measures
        .iter()
        .enumerate()
        .filter_map(|(axis, measure)| (*measure == ConvergenceMeasure::Lebesgue).then_some(axis))
        .collect();
    let cover = Cover::derive(&negative, &transverse, claim.axes.len())?;
    Some(Comparison {
        shapes,
        charts,
        cover,
        amplitude,
    })
}

impl ArrangementProof {
    pub(super) fn derive(
        context: &Context,
        source: &ConvergenceClaim,
    ) -> Option<Self> {
        let expected = comparison(source)?;
        let amplitude = AmplitudeProof::derive(context, source, &expected.amplitude)?;
        Some(Self {
            shapes: expected.shapes,
            charts: expected.charts,
            cover: expected.cover,
            amplitude,
        })
    }

    pub(super) fn check(
        &self,
        context: &Context,
        source: &ConvergenceClaim,
        replay: &mut Replay<'_>,
    ) -> bool {
        let Some(expected) = comparison(source) else {
            return false;
        };
        self.shapes == expected.shapes
            && self.charts == expected.charts
            && self.cover == expected.cover
            && self
                .amplitude
                .check(context, source, &expected.amplitude, replay)
    }

    pub(super) fn charts(&self) -> &[NullChart] {
        &self.charts
    }

    pub(super) fn max_rank(&self) -> usize {
        self.cover
            .masks
            .iter()
            .filter_map(|mask| {
                match mask {
                    | TubeMask::Feasible { rank, .. } => Some(*rank),
                    | TubeMask::Excluded { .. } => None,
                }
            })
            .max()
            .unwrap_or(0)
    }

    pub(super) fn quantitative_bound(
        &self,
        source: &ConvergenceClaim,
    ) -> Option<Rational> {
        self.power_integral(source, &Rational::one())
    }

    /// Use the L^theta margin of the cover and Hölder on the requested
    /// set, which may be a tube from a different term of the same sum.
    pub(super) fn restricted_bound(
        &self,
        source: &ConvergenceClaim,
        volume: &Rational,
    ) -> Option<Rational> {
        if volume.is_zero() {
            return Some(Rational::zero());
        }
        let power = &self.cover.integrability_power;
        let integral = self.power_integral(source, power)?;
        let reciprocal = power.recip();
        Some(
            positive_power_upper(&integral, &reciprocal)?
                * positive_power_upper(volume, &(Rational::one() - reciprocal))?,
        )
    }

    fn power_integral(
        &self,
        source: &ConvergenceClaim,
        factor: &Rational,
    ) -> Option<Rational> {
        let parts = finite_parts(source)?;
        let weights = ratios(source, true)?;
        let masses = parts
            .iter()
            .zip(&source.measures)
            .zip(&weights)
            .map(|((part, measure), weight)| tails::core_weight(part, *measure, weight))
            .collect::<Option<Vec<_>>>()?;
        if masses.iter().any(Zero::is_zero) {
            return Some(Rational::zero());
        }
        let mut coefficient = self.amplitude.bound()?.clone();
        for shape in &self.shapes {
            coefficient *= &shape.upper;
            if shape.order.is_positive() {
                let Event::Affine(form) = &shape.event else {
                    return None;
                };
                coefficient *= positive_power_upper(&affine_size(form, &parts)?, &shape.order)?;
            }
        }
        let volume = self.cover.power_integral(&masses, factor)?;
        Some(positive_power_upper(&coefficient, factor)? * volume)
    }
}

fn affine_size(
    affine: &AffineForm,
    parts: &[Part],
) -> Option<Rational> {
    let mut maximum = affine.offset.abs();
    for (part, coefficient) in parts.iter().zip(&affine.coefficients) {
        let Part::Core { lower, upper, .. } = part else {
            return None;
        };
        maximum += coefficient.abs() * lower.abs().max(upper.abs());
    }
    Some(maximum)
}

impl Cover {
    fn derive(
        forms: &[(&AffineForm, Rational)],
        transverse: &[usize],
        n: usize,
    ) -> Option<Self> {
        let total_order: Rational = forms.iter().map(|(_, p)| p).sum();
        let mut cutoff = Rational::one();
        let mut integrability_power = q(2);
        let mut masks = Vec::new();
        let mut bases = Vec::new();
        for mask in 0..(1usize << forms.len()) {
            let active: Vec<_> = forms
                .iter()
                .enumerate()
                .filter(|(i, _)| contains(mask, *i))
                .map(|(_, pair)| pair)
                .collect();
            let rows: Vec<_> = active.iter().map(|(form, _)| *form).collect();
            if let Some(witness) = linear::separation(&rows, n) {
                cutoff = cutoff.min(witness.cutoff());
                masks.push(TubeMask::Excluded { mask, witness });
                continue;
            }
            let rank = linear::transverse_rank(&rows, transverse);
            let order: Rational = active.iter().map(|(_, order)| order).sum();
            if !active.is_empty() {
                let deficit = rational_usize(rank) - &order;
                if !deficit.is_positive() {
                    return None;
                }
                integrability_power =
                    integrability_power.min(Rational::one() + deficit / (q(2) * &order));
                if rank == active.len() {
                    bases.push((mask, linear::best_minor(&rows, transverse)?));
                }
            }
            masks.push(TubeMask::Feasible { mask, order, rank });
        }
        Some(Self {
            cutoff,
            total_order,
            integrability_power,
            masks,
            bases,
        })
    }

    fn power_integral(
        &self,
        masses: &[Rational],
        factor: &Rational,
    ) -> Option<Rational> {
        // Every prefix of the greedy independent levels is a feasible
        // subset of the active mask. Its slack bounds the denominator
        // arising from the corresponding ordered-simplex integration.
        let slack = self
            .masks
            .iter()
            .filter_map(|entry| {
                match entry {
                    | TubeMask::Feasible { order, rank, .. } if *rank > 0 => {
                        Some(rational_usize(*rank) - factor * order)
                    },
                    | _ => None,
                }
            })
            .min()
            .unwrap_or_else(Rational::one);
        if !slack.is_positive() {
            return None;
        }
        let outside = self.cutoff.recip();
        let mut total = Rational::zero();
        for entry in &self.masks {
            let TubeMask::Feasible { mask, order, rank } = entry else {
                continue;
            };
            let inactive = positive_power_upper(&outside, &(factor * (&self.total_order - order)))?;
            if *rank == 0 {
                total += masses.iter().product::<Rational>() * inactive;
                continue;
            }
            // Order the level magnitudes in this mask and take the first
            // linearly independent levels. The intervening factors are
            // bounded by inverse powers of the last retained level.
            // A feasible prefix gives a positive simplex denominator
            // r - sum(q_i) at every retained rank r. Only the largest
            // outer-volume/Jacobian bound across bases is needed.
            let geometry = self
                .bases
                .iter()
                .filter(|(subset, basis)| (subset & mask) == *subset && basis.axes.len() == *rank)
                .map(|(_, basis)| {
                    masses
                        .iter()
                        .enumerate()
                        .filter(|(i, _)| !basis.axes.contains(i))
                        .map(|(_, size)| size)
                        .product::<Rational>()
                        / &basis.determinant
                })
                .max()?;
            let exponent = rational_usize(*rank) - factor * order;
            let sectors = (1..=usize::try_from(mask.count_ones()).ok()?)
                .map(rational_usize)
                .product::<Rational>();
            let rank = i32::try_from(*rank).ok()?;
            let simplex =
                q(2).pow(rank) * positive_power_upper(&self.cutoff, &exponent)? / slack.pow(rank);
            total += geometry * inactive * sectors * simplex;
        }
        Some(total)
    }
}

const fn contains(
    mask: usize,
    index: usize,
) -> bool {
    mask & (1usize << index) != 0
}

fn rational_usize(value: usize) -> Rational {
    Rational::from_integer(value.into())
}

#[cfg(test)]
mod tests {
    use super::super::super::BoxAxis;
    use super::super::super::BoxEndpoint;
    use super::super::super::Op;
    use super::super::super::RealForm;
    use super::*;

    #[test]
    fn replay_rejects_an_omitted_active_mask_chart_or_basis() {
        let slot = |i| Arc::new(AnalyticExpr::Coordinate(i));
        let scalar = |value| Arc::new(AnalyticExpr::Rational(q(value)));
        let invert_root = |level| {
            Arc::new(AnalyticExpr::Primitive(
                Op::IntegerPower(-1),
                vec![Arc::new(AnalyticExpr::Primitive(
                    Op::Sqrt,
                    vec![Arc::new(AnalyticExpr::Primitive(Op::Abs, vec![level]))],
                ))],
            ))
        };
        let difference = Arc::new(AnalyticExpr::Primitive(
            Op::Subtract,
            vec![slot(0), slot(1)],
        ));
        let sum = Arc::new(AnalyticExpr::Primitive(
            Op::Add,
            vec![slot(0), slot(1), scalar(1)],
        ));
        let axis = BoxAxis {
            lower: Some(BoxEndpoint::Closed(RealForm::constant(q(-1)))),
            upper: Some(BoxEndpoint::Closed(RealForm::constant(q(1)))),
        };
        let source = ConvergenceClaim {
            expression: Arc::new(AnalyticExpr::Primitive(
                Op::Multiply,
                vec![invert_root(difference), invert_root(sum)],
            )),
            axes: vec![axis; 2],
            measures: vec![ConvergenceMeasure::Lebesgue; 2],
            geometric_factors: Vec::new(),
            outer_symbols: std::collections::BTreeSet::new(),
        };
        let context = Context::default();
        let proof = ArrangementProof::derive(&context, &source).unwrap();
        let check = |proof: &ArrangementProof| proof.check(&context, &source, &mut Replay::Fast);
        assert!(check(&proof));
        let mut missing_mask = proof.clone();
        assert!(missing_mask.cover.masks.pop().is_some());
        assert!(!check(&missing_mask));
        let mut missing_chart = proof.clone();
        assert!(missing_chart.charts.pop().is_some());
        assert!(!check(&missing_chart));
        let mut missing_basis = proof;
        assert!(missing_basis.cover.bases.pop().is_some());
        assert!(!check(&missing_basis));
    }
}
