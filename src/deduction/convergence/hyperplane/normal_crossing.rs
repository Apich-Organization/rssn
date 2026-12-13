//! Finite covers of polynomial normal crossings on exact compact boxes.

mod jacobian;
mod region;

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
use super::chart;
use super::compact_axes;
use super::finite_parts;
use super::polynomial;
use super::positive_power_upper;
use super::power;
use super::q;
use crate::deduction::MeasureRegion;
use jacobian::Jacobian;
use power::Event;
use power::Shape;

const MAX_COVER_NODES: usize = 512;
const MAX_COVER_DEPTH: usize = 18;

/// One certified slice chart in a finite polynomial normal crossing cover.
///
/// Its map replaces `coordinates()` by `levels()` in matching order and
/// keeps all complementary coordinates fixed. It is injective on each
/// measured slice of `bounds()` and has a strictly positive Jacobian bound.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PolynomialChart {
    bounds: Vec<[Rational; 2]>,
    levels: Vec<Arc<AnalyticExpr>>,
    jacobian: Jacobian,
}

impl PolynomialChart {
    /// Inclusive rational lower and upper bounds in source slot order.
    #[must_use]
    pub fn bounds(&self) -> &[[Rational; 2]] {
        &self.bounds
    }

    /// Varying Lebesgue slots used by the chart.
    #[must_use]
    pub fn coordinates(&self) -> &[usize] {
        &self.jacobian.axes
    }

    /// Level functions replacing the varying slots.
    #[must_use]
    pub fn levels(&self) -> &[Arc<AnalyticExpr>] {
        &self.levels
    }

    /// Uniform strictly positive lower bound for the absolute determinant.
    #[must_use]
    pub const fn jacobian_lower(&self) -> &Rational {
        &self.jacobian.determinant_lower
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct NormalCrossingProof {
    shapes: Vec<Shape>,
    cover: Cover,
    amplitude: AmplitudeProof,
}

#[derive(Clone, Debug, Eq, PartialEq)]
enum Cover {
    Excluded,
    Cell(Box<CellProof>),
    Split {
        axis: usize,
        left: Box<Self>,
        right: Box<Self>,
    },
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct CellProof {
    bounds: Vec<[Rational; 2]>,
    ranges: Vec<LevelRange>,
    chart: Option<PolynomialChart>,
    integrability_power: Rational,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct LevelRange {
    upper: Rational,
    separation: Option<Rational>,
}

struct Geometry<'a> {
    shapes: &'a [Shape],
    levels: Vec<Arc<AnalyticExpr>>,
    measures: &'a [ConvergenceMeasure],
    leb: Vec<usize>,
    widths: Vec<Rational>,
    region: Option<&'a MeasureRegion>,
}

impl NormalCrossingProof {
    pub(in super::super) fn derive(
        context: &Context,
        source: &ConvergenceClaim,
        region: Option<&MeasureRegion>,
    ) -> Option<Self> {
        let parts = initial_parts(source)?;
        let (shapes, amplitude) = power::split_normal_crossing(&source.expression, parts.len())?;
        let geometry = Geometry::new(&shapes, source, region, &parts)?;
        let amplitude = AmplitudeProof::derive(context, source, &amplitude)?;
        let mut fuel = MAX_COVER_NODES;
        let cover = geometry.cover(&parts, MAX_COVER_DEPTH, &mut fuel)?;
        Some(Self {
            shapes,
            cover,
            amplitude,
        })
    }

    pub(in super::super) fn check(
        &self,
        context: &Context,
        source: &ConvergenceClaim,
        region: Option<&MeasureRegion>,
        replay: &mut Replay<'_>,
    ) -> bool {
        let Some(parts) = initial_parts(source) else {
            return false;
        };
        let Some((shapes, amplitude)) =
            power::split_normal_crossing(&source.expression, parts.len())
        else {
            return false;
        };
        let Some(geometry) = Geometry::new(&shapes, source, region, &parts) else {
            return false;
        };
        let mut fuel = MAX_COVER_NODES;
        self.shapes == shapes
            && geometry.check(&self.cover, &parts, MAX_COVER_DEPTH, &mut fuel)
            && self.amplitude.check(context, source, &amplitude, replay)
    }

    pub(in super::super) fn charts(&self) -> impl Iterator<Item = &PolynomialChart> {
        self.cover
            .cells()
            .into_iter()
            .filter_map(|cell| cell.chart.as_ref())
    }

    pub(in super::super) fn max_rank(&self) -> usize {
        self.charts()
            .map(|chart| chart.coordinates().len())
            .max()
            .unwrap_or(0)
    }

    pub(in super::super) fn quantitative_bound(
        &self,
        source: &ConvergenceClaim,
    ) -> Option<Rational> {
        let amplitude = self.amplitude.bound()?.clone();
        let weights = ratios(source, true)?;
        self.cover
            .cells()
            .into_iter()
            .map(|cell| {
                cell.power_integral(source, &self.shapes, &weights, &amplitude, &Rational::one())
            })
            .sum()
    }

    pub(in super::super) fn restricted_bound(
        &self,
        source: &ConvergenceClaim,
        tube_mass: &Rational,
    ) -> Option<Rational> {
        if tube_mass.is_zero() {
            return Some(Rational::zero());
        }
        let amplitude = self.amplitude.bound()?.clone();
        let weights = ratios(source, true)?;
        self.cover
            .cells()
            .into_iter()
            .map(|cell| {
                let power = &cell.integrability_power;
                let integral =
                    cell.power_integral(source, &self.shapes, &weights, &amplitude, power)?;
                let reciprocal = power.recip();
                Some(
                    positive_power_upper(&integral, &reciprocal)?
                        * positive_power_upper(tube_mass, &(Rational::one() - reciprocal))?,
                )
            })
            .sum()
    }

    pub(in super::super) fn tube_mass(
        &self,
        source: &ConvergenceClaim,
        radius: &Rational,
    ) -> Option<Rational> {
        let weights = ratios(source, true)?;
        self.cover
            .cells()
            .into_iter()
            .map(|cell| cell.tube_mass(source, &weights, radius))
            .sum()
    }
}

impl Cover {
    fn cells(&self) -> Vec<&CellProof> {
        let mut pending = vec![self];
        let mut cells = Vec::new();
        while let Some(node) = pending.pop() {
            match node {
                | Self::Cell(cell) => cells.push(cell.as_ref()),
                | Self::Split { left, right, .. } => {
                    pending.extend([right.as_ref(), left.as_ref()]);
                },
                | Self::Excluded => {},
            }
        }
        cells
    }
}

impl<'a> Geometry<'a> {
    fn new(
        shapes: &'a [Shape],
        source: &'a ConvergenceClaim,
        region: Option<&'a MeasureRegion>,
        parts: &[Part],
    ) -> Option<Self> {
        let levels = shapes
            .iter()
            .map(|shape| {
                match &shape.event {
                    | Event::Affine(level) => chart::affine_level(level),
                    | Event::Polynomial(level) => Arc::clone(level),
                }
            })
            .collect();
        let leb: Vec<_> = source
            .measures
            .iter()
            .enumerate()
            .filter_map(|(axis, measure)| {
                (*measure == ConvergenceMeasure::Lebesgue).then_some(axis)
            })
            .collect();
        if leb.is_empty() {
            return None;
        }
        let widths = parts.iter().map(width).collect::<Option<_>>()?;
        Some(Self {
            shapes,
            levels,
            measures: &source.measures,
            leb,
            widths,
            region,
        })
    }

    fn cell(
        &self,
        parts: &[Part],
    ) -> Option<CellProof> {
        if self.first_discrete_split(parts).is_some() {
            return None;
        }
        let ranges = self
            .levels
            .iter()
            .map(|level| {
                let value = polynomial::value_interval(level, parts)?;
                Some(LevelRange {
                    upper: value.magnitude_upper(),
                    separation: value.zero_separation(),
                })
            })
            .collect::<Option<Vec<_>>>()?;
        let mut active = Vec::new();
        let mut integrability_power = q(2);
        for (i, range) in ranges.iter().enumerate() {
            if range.separation.is_some() {
                continue;
            }
            active.push(self.levels[i].as_ref());
            let order = &self.shapes[i].order;
            if order <= &(-Rational::one()) {
                return None;
            }
            if order.is_negative() {
                let margin = Rational::one() + order;
                integrability_power =
                    integrability_power.min(Rational::one() + margin / (q(2) * -order));
            }
        }
        let bounds: Vec<_> = parts
            .iter()
            .map(|part| {
                let (lo, hi) = interval(part)?;
                Some([lo.clone(), hi.clone()])
            })
            .collect::<Option<_>>()?;
        let chart = if active.is_empty() {
            None
        } else {
            let jacobian = jacobian::select(&active, parts, &self.leb)?;
            let levels = self
                .levels
                .iter()
                .zip(&ranges)
                .filter(|(_, range)| range.separation.is_none())
                .map(|(level, _)| Arc::clone(level))
                .collect();
            Some(PolynomialChart {
                bounds: bounds.clone(),
                levels,
                jacobian,
            })
        };
        Some(CellProof {
            bounds,
            ranges,
            chart,
            integrability_power,
        })
    }

    fn first_discrete_split(
        &self,
        parts: &[Part],
    ) -> Option<usize> {
        self.measures.iter().zip(parts).position(|(measure, part)| {
            *measure == ConvergenceMeasure::Counting
                && width(part).is_some_and(|size| size.is_positive())
        })
    }

    fn split_choice(
        &self,
        parts: &[Part],
    ) -> Option<usize> {
        self.first_discrete_split(parts).or_else(|| {
            self.leb
                .iter()
                .filter_map(|&axis| {
                    let size = width(parts.get(axis)?)?;
                    (size.is_positive() && self.widths[axis].is_positive())
                        .then(|| (size / &self.widths[axis], axis))
                })
                .max()
                .map(|(_, axis)| axis)
        })
    }

    fn bisect(
        &self,
        parts: &[Part],
        axis: usize,
    ) -> Option<(Vec<Part>, Vec<Part>)> {
        let part = parts.get(axis)?;
        let (lo, hi) = interval(part)?;
        if lo >= hi {
            return None;
        }
        let middle = center(part)?;
        let (left_end, right_start) = if self.measures[axis] == ConvergenceMeasure::Counting {
            let left = middle.floor();
            let next = &left + Rational::one();
            (left, next)
        } else {
            (middle.clone(), middle)
        };
        let mut left = parts.to_vec();
        let mut right = parts.to_vec();
        left[axis] = closed(lo.clone(), left_end);
        right[axis] = closed(right_start, hi.clone());
        Some((left, right))
    }

    fn empty(
        &self,
        parts: &[Part],
    ) -> bool {
        self.region
            .is_some_and(|region| region::excluded(region, parts))
    }

    fn cover(
        &self,
        parts: &[Part],
        depth: usize,
        fuel: &mut usize,
    ) -> Option<Cover> {
        *fuel = fuel.checked_sub(1)?;
        if self.empty(parts) {
            return Some(Cover::Excluded);
        }
        if let Some(cell) = self.cell(parts) {
            return Some(Cover::Cell(Box::new(cell)));
        }
        let next_depth = depth.checked_sub(1)?;
        let axis = self.split_choice(parts)?;
        let (left, right) = self.bisect(parts, axis)?;
        Some(Cover::Split {
            axis,
            left: Box::new(self.cover(&left, next_depth, fuel)?),
            right: Box::new(self.cover(&right, next_depth, fuel)?),
        })
    }

    fn check(
        &self,
        proof: &Cover,
        parts: &[Part],
        depth: usize,
        fuel: &mut usize,
    ) -> bool {
        let Some(remaining) = fuel.checked_sub(1) else {
            return false;
        };
        *fuel = remaining;
        match proof {
            | Cover::Excluded => self.empty(parts),
            | Cover::Cell(expected) => self.cell(parts).as_ref() == Some(expected.as_ref()),
            | Cover::Split { axis, left, right } => {
                let Some(next_depth) = depth.checked_sub(1) else {
                    return false;
                };
                let Some((left_box, right_box)) = self.bisect(parts, *axis) else {
                    return false;
                };
                self.check(left, &left_box, next_depth, fuel)
                    && self.check(right, &right_box, next_depth, fuel)
            },
        }
    }
}

impl CellProof {
    fn outer_mass(
        &self,
        source: &ConvergenceClaim,
        weights: &[Rational],
    ) -> Option<Rational> {
        let axes = self
            .chart
            .as_ref()
            .map_or(&[] as &[usize], PolynomialChart::coordinates);
        self.bounds
            .iter()
            .zip(&source.measures)
            .zip(weights)
            .enumerate()
            .filter(|(i, _)| !axes.contains(i))
            .map(|(_, (([lo, hi], measure), weight))| {
                tails::core_weight(&closed(lo.clone(), hi.clone()), *measure, weight)
            })
            .product()
    }

    fn jacobian_lower(&self) -> Rational {
        self.chart
            .as_ref()
            .map_or_else(Rational::one, |chart| chart.jacobian_lower().clone())
    }

    fn power_integral(
        &self,
        source: &ConvergenceClaim,
        shapes: &[Shape],
        weights: &[Rational],
        amplitude: &Rational,
        power: &Rational,
    ) -> Option<Rational> {
        let coefficient = shapes
            .iter()
            .map(|shape| &shape.upper)
            .product::<Rational>()
            * amplitude;
        let mut bound = self.outer_mass(source, weights)?
            * positive_power_upper(&coefficient, power)?
            / self.jacobian_lower();
        for (shape, range) in shapes.iter().zip(&self.ranges) {
            let order = &shape.order * power;
            bound *= if let Some(separation) = &range.separation {
                if order.is_negative() {
                    positive_power_upper(&separation.recip(), &(-order))?
                } else {
                    positive_power_upper(&range.upper, &order)?
                }
            } else {
                let integrated = Rational::one() + order;
                if !integrated.is_positive() {
                    return None;
                }
                q(2) * positive_power_upper(&range.upper, &integrated)? / integrated
            };
        }
        Some(bound)
    }

    fn tube_mass(
        &self,
        source: &ConvergenceClaim,
        weights: &[Rational],
        radius: &Rational,
    ) -> Option<Rational> {
        if self.chart.is_none() {
            return Some(Rational::zero());
        }
        let active = self
            .ranges
            .iter()
            .filter(|range| range.separation.is_none())
            .collect::<Vec<_>>();
        let image_volume = active
            .iter()
            .enumerate()
            .map(|(i, range)| {
                let cut = q(2) * radius.min(&range.upper);
                let complement = active
                    .iter()
                    .enumerate()
                    .filter(|(j, _)| *j != i)
                    .map(|(_, other)| q(2) * &other.upper)
                    .product::<Rational>();
                cut * complement
            })
            .sum::<Rational>();
        Some(self.outer_mass(source, weights)? * image_volume / self.jacobian_lower())
    }
}

fn initial_parts(source: &ConvergenceClaim) -> Option<Vec<Part>> {
    if !(1..=super::super::MAX_AXES).contains(&source.axes.len())
        || source.axes.len() != source.measures.len()
        || !compact_axes(&source.axes)
    {
        return None;
    }
    finite_parts(source)?
        .iter()
        .zip(&source.measures)
        .map(|(part, measure)| {
            if *measure == ConvergenceMeasure::Counting {
                let (lo, hi) = tails::integer_range(part)?;
                (lo <= hi).then(|| closed(Rational::from_integer(lo), Rational::from_integer(hi)))
            } else {
                let (lo, hi) = interval(part)?;
                (lo < hi).then(|| closed(lo.clone(), hi.clone()))
            }
        })
        .collect()
}

const fn interval(part: &Part) -> Option<(&Rational, &Rational)> {
    let Part::Core { lower, upper, .. } = part else {
        return None;
    };
    Some((lower, upper))
}

fn width(part: &Part) -> Option<Rational> {
    let (lo, hi) = interval(part)?;
    Some(hi - lo)
}

fn center(part: &Part) -> Option<Rational> {
    let (lo, hi) = interval(part)?;
    Some((lo + hi) / q(2))
}

const fn closed(
    lower: Rational,
    upper: Rational,
) -> Part {
    Part::Core {
        lower,
        upper,
        lower_closed: true,
        upper_closed: true,
    }
}

fn point(value: Rational) -> Part {
    closed(value.clone(), value)
}

#[cfg(test)]
mod tests {
    use super::super::super::BTreeSet;
    use super::super::super::BoxAxis;
    use super::super::super::BoxEndpoint;
    use super::super::super::Op;
    use super::super::super::RealForm;
    use super::*;

    fn sphere_claim() -> ConvergenceClaim {
        let power = |slot| {
            Arc::new(AnalyticExpr::Primitive(
                Op::IntegerPower(2),
                vec![Arc::new(AnalyticExpr::Coordinate(slot))],
            ))
        };
        let one = Arc::new(AnalyticExpr::Rational(Rational::one()));
        let circle = Arc::new(AnalyticExpr::Primitive(
            Op::Subtract,
            vec![
                Arc::new(AnalyticExpr::Primitive(Op::Add, vec![power(0), power(1)])),
                Arc::clone(&one),
            ],
        ));
        let magnitude = Arc::new(AnalyticExpr::Primitive(Op::Abs, vec![circle]));
        let root = Arc::new(AnalyticExpr::Primitive(Op::Sqrt, vec![magnitude]));
        let expression = Arc::new(AnalyticExpr::Primitive(Op::Divide, vec![one, root]));
        let axis = BoxAxis {
            lower: Some(BoxEndpoint::Closed(RealForm::constant(q(-2)))),
            upper: Some(BoxEndpoint::Closed(RealForm::constant(q(2)))),
        };
        ConvergenceClaim {
            expression,
            axes: vec![axis; 2],
            measures: vec![ConvergenceMeasure::Lebesgue; 2],
            geometric_factors: Vec::new(),
            outer_symbols: BTreeSet::new(),
        }
    }

    fn first_chart(cover: &mut Cover) -> Option<&mut PolynomialChart> {
        match cover {
            | Cover::Cell(cell) => cell.chart.as_mut(),
            | Cover::Split { left, right, .. } => first_chart(left).or_else(|| first_chart(right)),
            | Cover::Excluded => None,
        }
    }

    #[test]
    fn replay_rejects_an_omitted_box_and_an_inflated_jacobian() {
        let source = sphere_claim();
        let context = Context::default();
        let proof = NormalCrossingProof::derive(&context, &source, None).unwrap();
        let check =
            |proof: &NormalCrossingProof| proof.check(&context, &source, None, &mut Replay::Fast);
        assert!(check(&proof));

        let mut omitted_cell = proof.clone();
        let Cover::Split { left, .. } = &mut omitted_cell.cover else {
            panic!("a circle has an exact multi-box cover");
        };
        **left = Cover::Excluded;
        assert!(!check(&omitted_cell));

        let mut inflated = proof;
        first_chart(&mut inflated.cover)
            .unwrap()
            .jacobian
            .determinant_lower *= q(2);
        assert!(!check(&inflated));
    }
}
