//! A finite proof model for IEEE-754 comparisons. The exact-real theory
//! does not apply to a machine register unless a caller proves a separate
//! interpretation.

use super::Operand;
use super::Relation;

/// Possible binary64 value classes on a control-flow edge.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct FloatClasses(u16);

/// A binary64 classification predicate with exact true and false edges.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum FloatClassTest {
    /// Includes ordinary finite values and both signed zeros.
    Finite,
    /// Includes positive and negative infinity.
    Infinite,
    /// Includes all NaN encodings.
    Nan,
}

impl FloatClassTest {
    /// Values compatible with this outcome of the predicate.
    #[must_use]
    pub const fn edge(
        self,
        taken: bool,
    ) -> FloatClasses {
        let classes = match self {
            | Self::Finite => FloatClasses::FINITE,
            | Self::Infinite => FloatClasses::INFINITIES,
            | Self::Nan => FloatClasses::NAN,
        };
        if taken {
            classes
        } else {
            FloatClasses(FloatClasses::ANY.0 & !classes.0)
        }
    }
}

impl FloatClasses {
    /// No information about the register.
    pub const ANY: Self = Self(0x7ff);
    /// Ordered values at least 1, including positive infinity.
    pub const AT_LEAST_ONE: Self = Self::POSITIVE_ONE
        .union(Self::LARGE_POSITIVE)
        .union(Self::POSITIVE_INFINITY);
    /// All finite values, including the two signed zeros.
    pub const FINITE: Self = Self::NEGATIVE_FINITE
        .union(Self::ZEROS)
        .union(Self::POSITIVE_FINITE);
    /// Both infinities.
    pub const INFINITIES: Self = Self::NEGATIVE_INFINITY.union(Self::POSITIVE_INFINITY);
    const LARGE_NEGATIVE: Self = Self(1 << 2);
    const LARGE_POSITIVE: Self = Self(1 << 9);
    const NAN: Self = Self(1 << 0);
    /// Values for which the ordered comparison `x < 0` is true.
    pub const NEGATIVE: Self = Self::NEGATIVE_INFINITY.union(Self::NEGATIVE_FINITE);
    const NEGATIVE_FINITE: Self = Self::LARGE_NEGATIVE
        .union(Self::NEGATIVE_ONE)
        .union(Self::NEGATIVE_FRACTION);
    const NEGATIVE_FRACTION: Self = Self(1 << 4);
    const NEGATIVE_INFINITY: Self = Self(1 << 1);
    const NEGATIVE_ONE: Self = Self(1 << 3);
    const NEGATIVE_ZERO: Self = Self(1 << 5);
    /// No binary64 values.
    pub const NONE: Self = Self(0);
    /// Ordered values strictly between −1 and 1.
    pub const OPEN_UNIT_INTERVAL: Self = Self::NEGATIVE_FRACTION
        .union(Self::ZEROS)
        .union(Self::POSITIVE_FRACTION);
    /// Finite values satisfying the ordered comparison `x > 0`.
    pub const POSITIVE_FINITE: Self = Self::POSITIVE_FRACTION
        .union(Self::POSITIVE_ONE)
        .union(Self::LARGE_POSITIVE);
    const POSITIVE_FRACTION: Self = Self(1 << 7);
    const POSITIVE_INFINITY: Self = Self(1 << 10);
    const POSITIVE_ONE: Self = Self(1 << 8);
    const POSITIVE_ZERO: Self = Self(1 << 6);
    /// Ordered values between −1 and 1, including both endpoints.
    pub const UNIT_INTERVAL: Self = Self::OPEN_UNIT_INTERVAL
        .union(Self::NEGATIVE_ONE)
        .union(Self::POSITIVE_ONE);
    /// Both signed representations of zero.
    pub const ZEROS: Self = Self::NEGATIVE_ZERO.union(Self::POSITIVE_ZERO);

    /// Classify a literal without rounding or normalizing signed zero.
    #[must_use]
    pub const fn literal(value: f64) -> Self {
        if value.is_nan() {
            Self::NAN
        } else if value == f64::NEG_INFINITY {
            Self::NEGATIVE_INFINITY
        } else if value == f64::INFINITY {
            Self::POSITIVE_INFINITY
        } else if value == 0.0 {
            if value.is_sign_negative() {
                Self::NEGATIVE_ZERO
            } else {
                Self::POSITIVE_ZERO
            }
        } else if value < -1.0 {
            Self::LARGE_NEGATIVE
        } else if value.to_bits() == (-1.0_f64).to_bits() {
            Self::NEGATIVE_ONE
        } else if value < 0.0 {
            Self::NEGATIVE_FRACTION
        } else if value < 1.0 {
            Self::POSITIVE_FRACTION
        } else if value.to_bits() == 1.0_f64.to_bits() {
            Self::POSITIVE_ONE
        } else {
            Self::LARGE_POSITIVE
        }
    }

    /// Possibilities when both facts hold on a path.
    #[must_use]
    pub const fn intersect(
        self,
        other: Self,
    ) -> Self {
        Self(self.0 & other.0)
    }

    /// Possibilities across a control-flow join.
    #[must_use]
    pub const fn union(
        self,
        other: Self,
    ) -> Self {
        Self(self.0 | other.0)
    }

    /// Values outside the given classes.
    #[must_use]
    pub const fn complement(self) -> Self {
        Self(Self::ANY.0 & !self.0)
    }

    /// Whether there is no value of either specified class.
    #[must_use]
    pub const fn excludes(
        self,
        other: Self,
    ) -> bool {
        self.0 & other.0 == 0
    }

    /// Every possible value belongs to the domain `allowed`.
    #[must_use]
    pub const fn confined_to(
        self,
        allowed: Self,
    ) -> bool {
        self.0 & !allowed.0 == 0
    }

    /// Whether the edge is impossible in this model.
    #[must_use]
    pub const fn is_empty(self) -> bool {
        self.0 == 0
    }

    /// The classes containing at least one value with the requested
    /// comparison result. Tests against ±1, both signed zeros, infinities
    /// and NaN distinguish entire classes. Other finite cuts retain a class
    /// on both edges if it contains values with both outcomes.
    #[must_use]
    pub fn comparison_edge(
        relation: Relation,
        literal_side: Operand,
        literal: f64,
        taken: bool,
    ) -> Self {
        if matches!(relation, Relation::Eq | Relation::Ne) {
            if literal.is_nan() {
                return if taken == (relation == Relation::Ne) {
                    Self::ANY
                } else {
                    Self::NONE
                };
            }
            let equal = if literal == 0.0 {
                Self::ZEROS
            } else {
                Self::literal(literal)
            };
            if taken == (relation == Relation::Eq) {
                return equal;
            }
            if literal == 0.0
                || literal.abs().to_bits() == 1.0_f64.to_bits()
                || literal.is_infinite()
            {
                return equal.complement();
            }
            return Self::ANY;
        }
        let compare: fn(f64, f64) -> bool = match relation {
            | Relation::Lt => |a, b| a < b,
            | Relation::Le => |a, b| a <= b,
            | Relation::Gt => |a, b| a > b,
            | Relation::Ge => |a, b| a >= b,
            | Relation::Eq | Relation::Ne => unreachable!(),
        };
        let matches_outcome = |value| {
            (match literal_side {
                | Operand::Left => compare(literal, value),
                | Operand::Right => compare(value, literal),
            }) == taken
        };
        let min_positive = f64::from_bits(1);
        let extrema = [
            (Self::NAN, f64::NAN, f64::NAN),
            (
                Self::NEGATIVE_INFINITY,
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
            ),
            (Self::LARGE_NEGATIVE, -f64::MAX, -1.0_f64.next_up()),
            (Self::NEGATIVE_ONE, -1.0, -1.0),
            (Self::NEGATIVE_FRACTION, -1.0_f64.next_down(), -min_positive),
            (Self::NEGATIVE_ZERO, -0.0, -0.0),
            (Self::POSITIVE_ZERO, 0.0, 0.0),
            (Self::POSITIVE_FRACTION, min_positive, 1.0_f64.next_down()),
            (Self::POSITIVE_ONE, 1.0, 1.0),
            (Self::LARGE_POSITIVE, 1.0_f64.next_up(), f64::MAX),
            (Self::POSITIVE_INFINITY, f64::INFINITY, f64::INFINITY),
        ];
        extrema
            .into_iter()
            .filter(|&(_, lower, upper)| matches_outcome(lower) || matches_outcome(upper))
            .fold(Self::NONE, |classes, (class, _, _)| classes.union(class))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ordered_edges_distinguish_nan_infinities_and_signed_zero() {
        let right = Operand::Right;
        let positive = FloatClasses::comparison_edge(Relation::Gt, right, 0.0, true);
        assert!(positive.excludes(FloatClasses::ZEROS.union(FloatClasses::NAN)));
        assert!(!positive.excludes(FloatClasses::POSITIVE_INFINITY));
        let negative_or_nan = FloatClasses::comparison_edge(Relation::Ge, right, -0.0, false);
        assert!(negative_or_nan.excludes(FloatClasses::ZEROS));
        assert!(!negative_or_nan.excludes(FloatClasses::NAN));
        let above_lower = FloatClasses::comparison_edge(Relation::Gt, right, -4.0, true);
        let below_upper = FloatClasses::comparison_edge(Relation::Lt, right, 4.0, true);
        assert!(
            above_lower
                .intersect(below_upper)
                .excludes(FloatClasses::INFINITIES)
        );
    }
}
