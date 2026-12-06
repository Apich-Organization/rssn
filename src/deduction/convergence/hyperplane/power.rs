//! Exact factoring of real affine magnitudes with the original domain guards.

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::Arc;
use super::super::Op;
use super::super::Rational;
use super::super::estimate;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct AffineForm {
    pub(super) offset: Rational,
    pub(super) coefficients: Vec<Rational>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) enum Event {
    Affine(AffineForm),
    Polynomial(Arc<AnalyticExpr>),
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Shape {
    pub(super) event: Event,
    pub(super) order: Rational,
    pub(super) upper: Rational,
    lower: Rational,
    // Signs of the original power for L<0 and for L>0, respectively.
    negative: [bool; 2],
    may_be_partial_at_zero: bool,
}

impl Shape {
    fn from_affine(
        offset: Rational,
        coefficients: Vec<Rational>,
    ) -> Option<Self> {
        let scale = coefficients
            .iter()
            .find(|coefficient| !coefficient.is_zero())?
            .clone();
        let magnitude = scale.abs();
        Some(Self {
            event: Event::Affine(AffineForm {
                offset: offset / &scale,
                coefficients: coefficients
                    .into_iter()
                    .map(|value| value / &scale)
                    .collect(),
            }),
            order: Rational::one(),
            upper: magnitude.clone(),
            lower: magnitude,
            negative: [scale.is_positive(), scale.is_negative()],
            may_be_partial_at_zero: false,
        })
    }

    fn product(
        self,
        other: Self,
    ) -> Option<Self> {
        if self.event != other.event {
            return None;
        }
        Some(Self {
            event: self.event,
            order: self.order + other.order,
            upper: self.upper * other.upper,
            lower: self.lower * other.lower,
            negative: [
                self.negative[0] ^ other.negative[0],
                self.negative[1] ^ other.negative[1],
            ],
            may_be_partial_at_zero: self.may_be_partial_at_zero || other.may_be_partial_at_zero,
        })
    }

    fn scaled(
        mut self,
        scalar: &Rational,
    ) -> Option<Self> {
        if scalar.is_zero() {
            return None;
        }
        let magnitude = scalar.abs();
        self.upper *= &magnitude;
        self.lower *= magnitude;
        if scalar.is_negative() {
            self.negative = self.negative.map(|sign| !sign);
        }
        Some(self)
    }

    fn inverted(self) -> Self {
        Self {
            event: self.event,
            order: -self.order,
            upper: self.lower.recip(),
            lower: self.upper.recip(),
            negative: self.negative,
            may_be_partial_at_zero: true,
        }
    }

    fn integer_power(
        self,
        exponent: i32,
    ) -> Option<Self> {
        let magnitude = i32::try_from(exponent.unsigned_abs()).ok()?;
        if magnitude > 48 {
            return None;
        }
        let base = if exponent < 0 {
            self.inverted()
        } else {
            self
        };
        Some(Self {
            event: base.event,
            order: base.order * Rational::from_integer(magnitude.into()),
            upper: base.upper.pow(magnitude),
            lower: base.lower.pow(magnitude),
            negative: if magnitude % 2 == 0 {
                [false; 2]
            } else {
                base.negative
            },
            may_be_partial_at_zero: base.may_be_partial_at_zero,
        })
    }

    fn radical(
        self,
        degree: i32,
    ) -> Option<Self> {
        if degree == 2 && self.negative.into_iter().any(|sign| sign) {
            return None;
        }
        Some(Self {
            event: self.event,
            order: self.order / Rational::from_integer(degree.into()),
            upper: self.upper.max(Rational::one()),
            lower: self.lower.min(Rational::one()),
            negative: self.negative,
            may_be_partial_at_zero: self.may_be_partial_at_zero,
        })
    }
}

fn arithmetic_constant(
    expression: &AnalyticExpr,
    dimensions: usize,
) -> Option<Rational> {
    let (constant, coefficients) = estimate::total_affine(expression, dimensions)?;
    coefficients.iter().all(Zero::is_zero).then_some(constant)
}

fn pure(
    expression: &AnalyticExpr,
    dimensions: usize,
) -> Option<Shape> {
    if let Some((offset, coefficients)) = estimate::total_affine(expression, dimensions) {
        return Shape::from_affine(offset, coefficients);
    }
    monomial(expression, dimensions).or_else(|| {
        if !super::polynomial::total_polynomial(expression, dimensions) {
            return None;
        }
        Some(Shape {
            event: Event::Polynomial(Arc::new(expression.clone())),
            order: Rational::one(),
            upper: Rational::one(),
            lower: Rational::one(),
            negative: [true, false],
            may_be_partial_at_zero: false,
        })
    })
}

fn monomial(
    expression: &AnalyticExpr,
    dimensions: usize,
) -> Option<Shape> {
    let AnalyticExpr::Primitive(operation, arguments) = expression else {
        return None;
    };
    let recurse = |arg: &AnalyticExpr| pure(arg, dimensions);
    match (operation, arguments.as_slice()) {
        | (Op::Abs, [arg]) => {
            let mut factor = recurse(arg)?;
            factor.negative = [false; 2];
            Some(factor)
        },
        | (Op::Negate, [arg]) => recurse(arg)?.scaled(&(-Rational::one())),
        | (Op::IntegerPower(exponent), [arg]) => recurse(arg)?.integer_power(*exponent),
        | (Op::Sqrt, [arg]) => recurse(arg)?.radical(2),
        | (Op::Cbrt, [arg]) => recurse(arg)?.radical(3),
        | (Op::Multiply, _) => {
            let mut shape = None::<Shape>;
            let mut scalar = Rational::one();
            for factor in arguments {
                if let Some(value) = arithmetic_constant(factor, dimensions) {
                    scalar *= value;
                } else {
                    let candidate = recurse(factor)?;
                    shape = Some(match shape {
                        | Some(current) => current.product(candidate)?,
                        | None => candidate,
                    });
                }
            }
            shape?.scaled(&scalar)
        },
        | (Op::Divide, [a, b]) => {
            if let Some(num) = arithmetic_constant(a, dimensions) {
                return recurse(b)?.inverted().scaled(&num);
            }
            if let Some(den) = arithmetic_constant(b, dimensions) {
                if den.is_zero() {
                    return None;
                }
                return recurse(a)?.scaled(&den.recip());
            }
            recurse(a)?.product(recurse(b)?.inverted())
        },
        | _ => None,
    }
}

const MAX_LEVEL_FACTORS: usize = 8;

fn insert_group(
    groups: &mut Vec<Shape>,
    shape: Shape,
) -> Option<()> {
    if let Some(position) = groups.iter().position(|old| old.event == shape.event) {
        let merged = groups.remove(position).product(shape)?;
        groups.insert(position, merged);
    } else {
        if groups.len() >= MAX_LEVEL_FACTORS {
            return None;
        }
        groups.push(shape);
    }
    Some(())
}

/// Expand a monomial into chart levels without erasing the original
/// signs and guards. Structural factoring precedes polynomial fallback
/// so a power of a product can expose each of its level sets.
fn level_monomial(
    expression: &AnalyticExpr,
    dimensions: usize,
    nonlinear: bool,
) -> Option<Vec<Shape>> {
    if let Some(shape) = pure(expression, dimensions)
        && matches!(shape.event, Event::Affine(_))
    {
        return Some(vec![shape]);
    }
    structural_monomial(expression, dimensions, nonlinear).or_else(|| {
        if !nonlinear || !super::polynomial::total_polynomial(expression, dimensions) {
            return None;
        }
        Some(vec![Shape {
            event: Event::Polynomial(Arc::new(expression.clone())),
            order: Rational::one(),
            upper: Rational::one(),
            lower: Rational::one(),
            negative: [true, false],
            may_be_partial_at_zero: false,
        }])
    })
}

fn structural_monomial(
    expression: &AnalyticExpr,
    dimensions: usize,
    nonlinear: bool,
) -> Option<Vec<Shape>> {
    let expand = |arg: &AnalyticExpr| level_monomial(arg, dimensions, nonlinear);
    let AnalyticExpr::Primitive(operation, arguments) = expression else {
        return None;
    };
    match (operation, arguments.as_slice()) {
        | (Op::Multiply, _) => {
            let mut scaling = Rational::one();
            let mut factors = Vec::new();
            for argument in arguments {
                if let Some(constant) = arithmetic_constant(argument, dimensions) {
                    scaling *= constant;
                } else {
                    for factor in expand(argument)? {
                        insert_group(&mut factors, factor)?;
                    }
                }
            }
            let first = factors.first_mut()?;
            *first = first.clone().scaled(&scaling)?;
            Some(factors)
        },
        | (Op::Divide, [a, b]) => {
            if let Some(scalar) = arithmetic_constant(a, dimensions) {
                let mut factors: Vec<_> = expand(b)?.into_iter().map(Shape::inverted).collect();
                let first = factors.first_mut()?;
                *first = first.clone().scaled(&scalar)?;
                return Some(factors);
            }
            let mut factors = expand(a)?;
            if let Some(scalar) = arithmetic_constant(b, dimensions) {
                if scalar.is_zero() {
                    return None;
                }
                let first = factors.first_mut()?;
                *first = first.clone().scaled(&scalar.recip())?;
            } else {
                for factor in expand(b)? {
                    insert_group(&mut factors, factor.inverted())?;
                }
            }
            Some(factors)
        },
        | (Op::Negate, [arg]) => {
            let mut factors = expand(arg)?;
            let first = factors.first_mut()?;
            *first = first.clone().scaled(&(-Rational::one()))?;
            Some(factors)
        },
        | (Op::IntegerPower(exponent), [arg]) => {
            expand(arg)?
                .into_iter()
                .map(|factor| factor.integer_power(*exponent))
                .collect()
        },
        | (Op::Abs | Op::Sqrt | Op::Cbrt, [arg]) => {
            let factors = expand(arg)?;
            if *operation == Op::Sqrt {
                let mut negative = false;
                for factor in &factors {
                    let [left, right] = factor.negative;
                    if left != right {
                        return None;
                    }
                    negative ^= right;
                }
                if negative {
                    return None;
                }
            }
            factors
                .into_iter()
                .map(|mut factor| {
                    if *operation != Op::Cbrt {
                        factor.negative = [false; 2];
                    }
                    match operation {
                        | Op::Abs => Some(factor),
                        | Op::Sqrt => factor.radical(2),
                        | Op::Cbrt => factor.radical(3),
                        | _ => None,
                    }
                })
                .collect()
        },
        | _ => None,
    }
}

struct Factor {
    source: Arc<AnalyticExpr>,
    shapes: Vec<Shape>,
}

pub(super) fn split(
    expression: &Arc<AnalyticExpr>,
    dimensions: usize,
) -> Option<(Shape, Arc<AnalyticExpr>)> {
    let mut factors = Vec::new();
    let recognize = |term: &AnalyticExpr| pure(term, dimensions).map(|p| vec![p]);
    collect(expression, false, &recognize, &mut factors);
    let event = factors
        .iter()
        .flat_map(|factor| &factor.shapes)
        .find(|candidate| candidate.may_be_partial_at_zero)?
        .event
        .clone();
    let (mut shapes, amplitude) = collect_groups(factors, &[event])?;
    Some((shapes.pop()?, amplitude))
}

pub(super) fn split_arrangement(
    expression: &Arc<AnalyticExpr>,
    dimensions: usize,
) -> Option<(Vec<Shape>, Arc<AnalyticExpr>)> {
    split_levels(expression, dimensions, false)
}

pub(super) fn split_normal_crossing(
    expression: &Arc<AnalyticExpr>,
    dimensions: usize,
) -> Option<(Vec<Shape>, Arc<AnalyticExpr>)> {
    split_levels(expression, dimensions, true)
}

fn split_levels(
    expression: &Arc<AnalyticExpr>,
    dimensions: usize,
    nonlinear: bool,
) -> Option<(Vec<Shape>, Arc<AnalyticExpr>)> {
    let mut factors = Vec::new();
    let recognize = |term: &AnalyticExpr| level_monomial(term, dimensions, nonlinear);
    collect(expression, false, &recognize, &mut factors);
    let mut events = Vec::new();
    for factor in &factors {
        if factor
            .shapes
            .iter()
            .any(|shape| shape.may_be_partial_at_zero)
        {
            for shape in &factor.shapes {
                if !events.contains(&shape.event) {
                    events.push(shape.event.clone());
                }
            }
        }
    }
    let required = if nonlinear { 1 } else { 2 };
    if !(required..=MAX_LEVEL_FACTORS).contains(&events.len()) {
        return None;
    }
    collect_groups(factors, &events)
}

fn collect_groups(
    factors: Vec<Factor>,
    events: &[Event],
) -> Option<(Vec<Shape>, Arc<AnalyticExpr>)> {
    let mut groups = Vec::new();
    let mut amplitude = Vec::new();
    for factor in factors {
        if !factor.shapes.is_empty()
            && factor
                .shapes
                .iter()
                .all(|candidate| events.contains(&candidate.event))
        {
            for candidate in factor.shapes {
                insert_group(&mut groups, candidate)?;
            }
        } else {
            amplitude.push(factor.source);
        }
    }
    let amplitude = match amplitude.len() {
        | 0 => Arc::new(AnalyticExpr::Rational(Rational::one())),
        | 1 => amplitude.pop()?,
        | _ => Arc::new(AnalyticExpr::Primitive(Op::Multiply, amplitude)),
    };
    Some((groups, amplitude))
}

fn collect(
    expression: &Arc<AnalyticExpr>,
    inverse: bool,
    recognize: &impl Fn(&AnalyticExpr) -> Option<Vec<Shape>>,
    factors: &mut Vec<Factor>,
) {
    let shapes = recognize(expression).unwrap_or_default();
    if shapes.is_empty()
        && let AnalyticExpr::Primitive(operation, arguments) = expression.as_ref()
    {
        match (operation, arguments.as_slice()) {
            | (Op::Multiply, _) => {
                for argument in arguments {
                    collect(argument, inverse, recognize, factors);
                }
                return;
            },
            | (Op::Divide, [numerator, denominator]) if !inverse => {
                collect(numerator, false, recognize, factors);
                collect(denominator, true, recognize, factors);
                return;
            },
            | (Op::Negate, [argument]) => {
                factors.push(Factor {
                    source: Arc::new(AnalyticExpr::Rational(-Rational::one())),
                    shapes: Vec::new(),
                });
                collect(argument, inverse, recognize, factors);
                return;
            },
            | _ => {},
        }
    }
    let (source, shapes) = if inverse {
        // A reciprocal which cannot be identified as a total power on the
        // chart stays in the amplitude, with all source guards unchanged.
        let reciprocal = Arc::new(AnalyticExpr::Primitive(
            Op::IntegerPower(-1),
            vec![Arc::clone(expression)],
        ));
        (
            reciprocal,
            shapes.into_iter().map(Shape::inverted).collect(),
        )
    } else {
        (Arc::clone(expression), shapes)
    };
    factors.push(Factor { source, shapes });
}
