//! Exact interval differentiation of total real polynomial chart levels.

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::Op;
use super::super::Part;
use super::super::Rational;
use super::super::estimate;
use super::super::polynomial::products;

const MAX_EXPONENT: u32 = 24;

pub(super) fn total_polynomial(
    source: &AnalyticExpr,
    n: usize,
) -> bool {
    match source {
        | AnalyticExpr::Coordinate(slot) => *slot < n,
        | AnalyticExpr::Rational(q) => q.denom() > &0.into(),
        | AnalyticExpr::Primitive(operation, arguments) => {
            match (operation, arguments.as_slice()) {
                | (Op::Add | Op::Multiply, _) => {
                    arguments.iter().all(|arg| total_polynomial(arg, n))
                },
                | (Op::Subtract, [a, b]) => total_polynomial(a, n) && total_polynomial(b, n),
                | (Op::Negate, [arg]) => total_polynomial(arg, n),
                | (Op::IntegerPower(exponent), [arg]) => {
                    *exponent >= 0
                        && exponent.unsigned_abs() <= MAX_EXPONENT
                        && total_polynomial(arg, n)
                },
                | (Op::Divide, [a, b]) => total_polynomial(a, n) && denominator(b, n).is_some(),
                | _ => false,
            }
        },
        | _ => false,
    }
}

fn denominator(
    source: &AnalyticExpr,
    n: usize,
) -> Option<Rational> {
    let (constant, coefficients) = estimate::total_affine(source, n)?;
    (!constant.is_zero() && coefficients.iter().all(Zero::is_zero)).then_some(constant)
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Interval {
    pub(super) lower: Rational,
    pub(super) upper: Rational,
}

impl Interval {
    pub(super) fn point(value: Rational) -> Self {
        Self {
            lower: value.clone(),
            upper: value,
        }
    }

    pub(super) fn negated(self) -> Self {
        Self {
            lower: -self.upper,
            upper: -self.lower,
        }
    }

    pub(super) fn add(
        self,
        other: Self,
    ) -> Self {
        Self {
            lower: self.lower + other.lower,
            upper: self.upper + other.upper,
        }
    }

    pub(super) fn multiply(
        &self,
        other: &Self,
    ) -> Self {
        let [lower, upper] = products(&self.lower, &self.upper, &other.lower, &other.upper);
        Self { lower, upper }
    }

    pub(super) fn magnitude_upper(&self) -> Rational {
        self.lower.abs().max(self.upper.abs())
    }

    pub(super) fn zero_separation(&self) -> Option<Rational> {
        if self.lower.is_positive() {
            Some(self.lower.clone())
        } else if self.upper.is_negative() {
            Some(-&self.upper)
        } else {
            None
        }
    }

    fn power(
        &self,
        exponent: i32,
    ) -> Self {
        if exponent == 0 {
            return Self::point(Rational::one());
        }
        if exponent % 2 != 0 {
            return Self {
                lower: self.lower.pow(exponent),
                upper: self.upper.pow(exponent),
            };
        }
        let lower = if self.lower.is_positive() || self.upper.is_negative() {
            self.lower.abs().min(self.upper.abs()).pow(exponent)
        } else {
            Rational::zero()
        };
        let upper = self.lower.abs().max(self.upper.abs()).pow(exponent);
        Self { lower, upper }
    }
}

struct Differential {
    value: Interval,
    slope: Interval,
}

impl Differential {
    fn constant(value: Rational) -> Self {
        Self {
            value: Interval::point(value),
            slope: Interval::point(Rational::zero()),
        }
    }

    fn negated(self) -> Self {
        Self {
            value: self.value.negated(),
            slope: self.slope.negated(),
        }
    }

    fn add(
        self,
        other: Self,
    ) -> Self {
        Self {
            value: self.value.add(other.value),
            slope: self.slope.add(other.slope),
        }
    }

    fn multiply(
        self,
        other: Self,
    ) -> Self {
        Self {
            value: self.value.multiply(&other.value),
            slope: self
                .slope
                .multiply(&other.value)
                .add(other.slope.multiply(&self.value)),
        }
    }

    fn power(
        self,
        exponent: i32,
    ) -> Self {
        if exponent == 0 {
            return Self::constant(Rational::one());
        }
        let coefficient = Interval::point(Rational::from_integer(exponent.into()));
        let slope = self
            .slope
            .multiply(&self.value.power(exponent - 1))
            .multiply(&coefficient);
        Self {
            value: self.value.power(exponent),
            slope,
        }
    }
}

fn evaluate(
    source: &AnalyticExpr,
    parts: &[Part],
    transverse: usize,
) -> Option<Differential> {
    let recurse = |child: &AnalyticExpr| evaluate(child, parts, transverse);
    match source {
        | AnalyticExpr::Rational(value) => Some(Differential::constant(value.clone())),
        | AnalyticExpr::Coordinate(slot) => {
            let Part::Core { lower, upper, .. } = parts.get(*slot)? else {
                return None;
            };
            if lower > upper {
                return None;
            }
            Some(Differential {
                value: Interval {
                    lower: lower.clone(),
                    upper: upper.clone(),
                },
                slope: Interval::point(if *slot == transverse {
                    Rational::one()
                } else {
                    Rational::zero()
                }),
            })
        },
        | AnalyticExpr::Primitive(operation, arguments) => {
            match (operation, arguments.as_slice()) {
                | (Op::Add, _) => {
                    arguments
                        .iter()
                        .try_fold(Differential::constant(Rational::zero()), |acc, arg| {
                            Some(acc.add(recurse(arg)?))
                        })
                },
                | (Op::Multiply, _) => {
                    arguments
                        .iter()
                        .try_fold(Differential::constant(Rational::one()), |acc, arg| {
                            Some(acc.multiply(recurse(arg)?))
                        })
                },
                | (Op::Subtract, [a, b]) => Some(recurse(a)?.add(recurse(b)?.negated())),
                | (Op::Negate, [a]) => Some(recurse(a)?.negated()),
                | (Op::IntegerPower(exponent), [a])
                    if *exponent >= 0 && exponent.unsigned_abs() <= MAX_EXPONENT =>
                {
                    Some(recurse(a)?.power(*exponent))
                },
                | (Op::Divide, [a, b]) => {
                    Some(
                        recurse(a)?
                            .multiply(Differential::constant(denominator(b, parts.len())?.recip())),
                    )
                },
                | _ => None,
            }
        },
        | _ => None,
    }
}

pub(super) fn slope_interval(
    source: &AnalyticExpr,
    parts: &[Part],
    slot: usize,
) -> Option<Interval> {
    Some(evaluate(source, parts, slot)?.slope)
}

pub(super) fn value_interval(
    source: &AnalyticExpr,
    parts: &[Part],
) -> Option<Interval> {
    Some(evaluate(source, parts, usize::MAX)?.value)
}

pub(super) fn slope_lower(
    source: &AnalyticExpr,
    parts: &[Part],
    slot: usize,
) -> Option<Rational> {
    slope_interval(source, parts, slot)?.zero_separation()
}

pub(super) fn magnitude_upper(
    source: &AnalyticExpr,
    parts: &[Part],
) -> Option<Rational> {
    Some(value_interval(source, parts)?.magnitude_upper())
}
