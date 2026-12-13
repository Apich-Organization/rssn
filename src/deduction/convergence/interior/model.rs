//! Local real-expression comparisons in powers of |x-alpha|.

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::AnalyticExpr;
use super::super::Op;
use super::super::Rational;
use super::super::polynomial::Quotient;
use super::super::polynomial::Sturm;
use super::super::tails::power_upper;
use super::roots::Factor;
use super::roots::Isolation;

pub(super) enum LocalExpr {
    Rational(Quotient),
    Operation(Op, Vec<Self>),
}

impl LocalExpr {
    pub(super) fn parse(source: &AnalyticExpr) -> Option<Self> {
        if let Some(q) = Quotient::parse(source, 0, false) {
            return Some(Self::Rational(q));
        }
        let AnalyticExpr::Primitive(op, arguments) = source else {
            return None;
        };
        match op {
            | Op::Add
            | Op::Subtract
            | Op::Multiply
            | Op::Divide
            | Op::Negate
            | Op::IntegerPower(_)
            | Op::Sqrt
            | Op::Cbrt
            | Op::Abs
            | Op::Heaviside => {
                Some(Self::Operation(
                    *op,
                    arguments
                        .iter()
                        .map(|arg| Self::parse(arg))
                        .collect::<Option<_>>()?,
                ))
            },
            | _ => None,
        }
    }

    pub(super) fn each_polynomial(
        &self,
        visit: &mut impl FnMut(&[Rational]) -> Option<()>,
    ) -> Option<()> {
        match self {
            | Self::Rational(value) => value.source_polynomials().try_for_each(visit),
            | Self::Operation(_, arguments) => {
                arguments
                    .iter()
                    .try_for_each(|arg| arg.each_polynomial(visit))
            },
        }
    }

    pub(super) fn bound(
        &self,
        root: &Isolation,
        sturm: &Sturm,
        left: bool,
    ) -> Option<LocalBound> {
        match self {
            | Self::Rational(value) => {
                // The exact reduced numerator can vanish identically, but
                // every original source guard must still hold off alpha.
                for guard in value.guards() {
                    root.polynomial_model(sturm, guard)?;
                }
                let divisor = LocalBound::polynomial(
                    root.polynomial_model(sturm, value.denominator())?,
                    left,
                );
                if value.numerator().is_empty() {
                    return Some(LocalBound::zero());
                }
                let numerator =
                    LocalBound::polynomial(root.polynomial_model(sturm, value.numerator())?, left);
                Some(numerator.multiply(divisor.inverse()?))
            },
            | Self::Operation(op, arguments) => {
                let mut terms = arguments.iter().map(|arg| arg.bound(root, sturm, left));
                match op {
                    | Op::Add => {
                        terms.try_fold(LocalBound::zero(), |sum, term| {
                            sum.add(term?, &root.width())
                        })
                    },
                    | Op::Multiply => {
                        terms.try_fold(LocalBound::one(), |product, term| {
                            Some(product.multiply(term?))
                        })
                    },
                    | Op::Subtract => {
                        let lhs = terms.next()??;
                        lhs.add(terms.next()??.negated(), &root.width())
                    },
                    | Op::Divide => Some(terms.next()??.multiply(terms.next()??.inverse()?)),
                    | Op::Negate => Some(terms.next()??.negated()),
                    | Op::IntegerPower(n) => terms.next()??.integer_power(*n),
                    | Op::Sqrt => terms.next()??.radical(2),
                    | Op::Cbrt => terms.next()??.radical(3),
                    | Op::Abs => {
                        let mut term = terms.next()??;
                        term.sign = 1;
                        Some(term)
                    },
                    | Op::Heaviside => {
                        let arg = terms.next()??;
                        if arg.upper.is_zero() {
                            Some(LocalBound::constant(q(2).recip()))
                        } else if arg.lower.is_positive() && arg.sign != 0 {
                            Some(if arg.sign > 0 {
                                LocalBound::one()
                            } else {
                                LocalBound::zero()
                            })
                        } else {
                            None
                        }
                    },
                    | _ => None,
                }
            },
        }
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct LocalBound {
    // lower * |x-alpha|^order <= |f(x)| <= upper * |x-alpha|^order.
    order: Rational,
    lower: Rational,
    upper: Rational,
    // The sign is unknown when zero, unless upper is also zero.
    sign: i8,
}

impl LocalBound {
    fn constant(value: Rational) -> Self {
        let sign = i8::from(value.is_positive());
        Self {
            order: Rational::zero(),
            lower: value.clone(),
            upper: value,
            sign,
        }
    }

    fn zero() -> Self {
        Self::constant(Rational::zero())
    }

    fn one() -> Self {
        Self::constant(Rational::one())
    }

    fn polynomial(
        factor: Factor,
        left: bool,
    ) -> Self {
        let side = if left && factor.order % 2 != 0 {
            -1
        } else {
            1
        };
        Self {
            order: q(factor.order),
            lower: factor.lower,
            upper: factor.upper,
            sign: side * factor.sign,
        }
    }

    const fn negated(mut self) -> Self {
        self.sign = -self.sign;
        self
    }

    fn multiply(
        self,
        other: Self,
    ) -> Self {
        if self.upper.is_zero() || other.upper.is_zero() {
            return Self::zero();
        }
        Self {
            order: self.order + other.order,
            lower: self.lower * other.lower,
            upper: self.upper * other.upper,
            sign: self.sign * other.sign,
        }
    }

    fn inverse(self) -> Option<Self> {
        self.lower.is_positive().then(|| {
            Self {
                order: -self.order,
                lower: self.upper.recip(),
                upper: self.lower.recip(),
                sign: self.sign,
            }
        })
    }

    fn integer_power(
        self,
        exponent: i32,
    ) -> Option<Self> {
        if exponent.unsigned_abs() > 48 {
            return None;
        }
        let base = if exponent < 0 {
            self.inverse()?
        } else {
            self
        };
        let magnitude = i32::try_from(exponent.unsigned_abs()).ok()?;
        if magnitude == 0 {
            return Some(Self::one());
        }
        let sign = if magnitude % 2 == 0 {
            1
        } else {
            base.sign
        };
        Some(Self {
            order: base.order * q(magnitude),
            lower: base.lower.pow(magnitude),
            upper: base.upper.pow(magnitude),
            sign,
        })
    }

    fn radical(
        self,
        degree: i32,
    ) -> Option<Self> {
        if self.upper.is_zero() {
            return Some(self);
        }
        if degree == 2 && self.sign != 1 {
            return None;
        }
        Some(Self {
            order: self.order / q(degree),
            lower: self.lower.min(Rational::one()),
            upper: self.upper.max(Rational::one()),
            sign: self.sign,
        })
    }

    fn add(
        self,
        other: Self,
        width: &Rational,
    ) -> Option<Self> {
        if self.upper.is_zero() {
            return Some(other);
        }
        if other.upper.is_zero() {
            return Some(self);
        }
        let (larger, smaller) = if self.order <= other.order {
            (self, other)
        } else {
            (other, self)
        };
        let smaller_scaled = if smaller.order == larger.order {
            smaller.upper
        } else {
            smaller.upper * power_upper(&width.recip(), &(&larger.order - &smaller.order))?
        };
        let same_sign = larger.sign != 0 && larger.sign == smaller.sign;
        let lower = if same_sign {
            larger.lower
        } else {
            (larger.lower - &smaller_scaled).max(Rational::zero())
        };
        let sign = if same_sign || lower.is_positive() {
            larger.sign
        } else {
            0
        };
        Some(Self {
            order: larger.order,
            lower,
            upper: larger.upper + smaller_scaled,
            sign,
        })
    }

    pub(super) fn divergent(&self) -> bool {
        self.order <= -Rational::one() && self.lower.is_positive()
    }

    pub(super) fn ordinary_divergent(&self) -> bool {
        self.divergent() && self.sign != 0
    }

    pub(super) fn integral_bound(
        &self,
        width: &Rational,
    ) -> Option<Rational> {
        if self.upper.is_zero() {
            return Some(Rational::zero());
        }
        let exponent = &self.order + Rational::one();
        if !exponent.is_positive() {
            return None;
        }
        Some(&self.upper * power_upper(&width.recip(), &(-&exponent))? / exponent)
    }
}

fn q(n: i32) -> Rational {
    Rational::from_integer(n.into())
}
