//! Verified local constraints for the two standard smooth quadratic charts.
//!
//! Ramified fibers split the numerator by parity of the two valuations.
//! Unramified fibers use the whole étale algebra or a checked root and its
//! negative. A named unit root over `K[x]/p` lifts uniquely modulo all `p^r`,
//! including a disjoint square-free block of closed base points.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "coordinate indices are bounded by the validated finite space and row budget"
)]

use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::One;
use num_traits::Signed;
use num_traits::ToPrimitive;
use num_traits::Zero;

use crate::kernels::sparse_exact::SparseMat;

use super::FiberOrders;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::coefficients::Coefficients;
use super::coefficients::Polynomials;
use super::coefficients::trim;

pub(super) enum NormalizedFiber<'a, C> {
    Ramified(&'a BigInt),
    Uniform(&'a BigInt),
    Split {
        root: Vec<C>,
        positive: &'a BigInt,
        negative: &'a BigInt,
    },
}

impl<'a, C: Clone + Eq> NormalizedFiber<'a, C> {
    pub(super) fn new<F: Coefficients<Value = C>>(
        field: &F,
        h: &[C],
        p: &[C],
        requested: &'a FiberOrders<C>,
    ) -> Result<Self, Stop> {
        let polynomials = Polynomials(field);
        let reduced = polynomials.rem(h, p).ok_or(Stop::Arithmetic)?;
        match requested {
            | FiberOrders::Uniform(order) => {
                if reduced.is_empty() {
                    Ok(Self::Ramified(order))
                } else {
                    Ok(Self::Uniform(order))
                }
            },
            | FiberOrders::Split {
                root,
                positive,
                negative,
            } => {
                if root.iter().any(|value| !field.admits(value)) {
                    return Err(Stop::Unsupported);
                }
                let root = polynomials.rem(root, p).ok_or(Stop::Arithmetic)?;
                if polynomials.gcd(&root, p).ok_or(Stop::Arithmetic)?.len() != 1
                    || polynomials
                        .rem(&polynomials.mul(&root, &root), p)
                        .ok_or(Stop::Arithmetic)?
                        != reduced
                {
                    return Err(Stop::Unsupported);
                }
                Ok(Self::Split {
                    root,
                    positive,
                    negative,
                })
            },
        }
    }

    pub(super) fn degree(
        &self,
        base_degree: usize,
    ) -> BigInt {
        let coefficient = match self {
            | Self::Ramified(order) => (*order).clone(),
            | Self::Uniform(order) => *order + *order,
            | Self::Split {
                positive, negative, ..
            } => *positive + *negative,
        };
        coefficient * BigInt::from(base_degree)
    }

    pub(super) fn pole_shift(
        &self,
        multiple: &BigInt,
    ) -> Result<usize, Stop> {
        let (minimum, ramification) = match self {
            | Self::Ramified(order) => (*order, 2),
            | Self::Uniform(order) => (*order, 1),
            | Self::Split {
                positive, negative, ..
            } => (std::cmp::min(*positive, *negative), 1),
        };
        if !minimum.is_negative() {
            return Ok(0);
        }
        (-(minimum * multiple))
            .div_ceil(&BigInt::from(ramification))
            .to_usize()
            .ok_or(Stop::Budget)
    }

    pub(super) fn constrain<F: Coefficients<Value = C>>(
        &self,
        h: &[C],
        p: &[C],
        multiple: &BigInt,
        shift: usize,
        reciprocal: bool,
        rows: &mut Rows<'_, F>,
    ) -> Result<(), Stop> {
        let field = rows.field;
        let required = |order: &BigInt, ramification| {
            let translated = order * multiple + BigInt::from(shift) * BigInt::from(ramification);
            if translated.is_negative() {
                return Err(Stop::Arithmetic);
            }
            translated.to_usize().ok_or(Stop::Budget)
        };
        let one = [field.embed(Q::one())];
        match self {
            | Self::Ramified(order) => {
                let r = required(order, 2)?;
                // ord(y)=1, and polynomials in the base variable have even
                // valuation. There can be no cancellation across parities.
                rows.constrain(p, r.div_ceil(2), [&one, &[]], reciprocal)?;
                rows.constrain(p, r / 2, [&[], &one], reciprocal)
            },
            | Self::Uniform(order) => {
                let r = required(order, 1)?;
                // Vanishing over the entire unramified fiber is divisibility
                // of both integral-basis coordinates by the same power.
                rows.constrain(p, r, [&one, &[]], reciprocal)?;
                rows.constrain(p, r, [&[], &one], reciprocal)
            },
            | Self::Split {
                root,
                positive,
                negative,
            } => {
                let positive = required(positive, 1)?;
                let negative = required(negative, 1)?;
                let common = positive.min(negative);
                if common != 0 {
                    rows.constrain(p, common, [&one, &[]], reciprocal)?;
                    rows.constrain(p, common, [&[], &one], reciprocal)?;
                }
                let max = positive.max(negative);
                if max == common {
                    return Ok(());
                }
                rows.check_block(p, max)?;
                let polynomials = Polynomials(field);
                let root = if negative > positive {
                    polynomials.neg(root)
                } else {
                    root.clone()
                };
                let lifted = lift_root(&polynomials, h, p, root, max)?;
                rows.constrain(p, max, [&one, &lifted], reciprocal)
            },
        }
    }
}

fn lift_root<F: Coefficients>(
    poly: &Polynomials<'_, F>,
    h: &[F::Value],
    p: &[F::Value],
    mut root: Vec<F::Value>,
    order: usize,
) -> Result<Vec<F::Value>, Stop> {
    let mut precision = 1;
    let two = poly.0.embed(Q::from_integer(2.into()));
    let mut modulus = p.to_vec();
    while precision < order {
        checkpoint()?;
        precision = precision.saturating_mul(2).min(order);
        modulus = poly.pow(p, precision);
        let derivative: Vec<_> = root.iter().map(|value| poly.0.mul(value, &two)).collect();
        let inverse = poly
            .inverse(&derivative, &modulus)
            .ok_or(Stop::Arithmetic)?;
        let error = poly.sub(&poly.mul(&root, &root), h);
        let error = poly.rem(&error, &modulus).ok_or(Stop::Arithmetic)?;
        let correction = poly.mul(&error, &inverse);
        root = poly
            .rem(&poly.sub(&root, &correction), &modulus)
            .ok_or(Stop::Arithmetic)?;
    }
    let square = poly.mul(&root, &root);
    if !poly
        .rem(&poly.sub(&square, h), &modulus)
        .ok_or(Stop::Arithmetic)?
        .is_empty()
    {
        return Err(Stop::Arithmetic);
    }
    Ok(root)
}

pub(super) struct Rows<'a, F: Coefficients> {
    field: &'a F,
    lengths: [usize; 2],
    equations: Vec<Vec<(usize, F::Value)>>,
    remaining: usize,
}

impl<'a, F: Coefficients> Rows<'a, F> {
    pub(super) const fn new(
        field: &'a F,
        lengths: [usize; 2],
        budget: usize,
    ) -> Self {
        Self {
            field,
            lengths,
            equations: Vec::new(),
            remaining: budget,
        }
    }

    fn check_block(
        &self,
        p: &[F::Value],
        order: usize,
    ) -> Result<usize, Stop> {
        let rows = (p.len() - 1).checked_mul(order).ok_or(Stop::Budget)?;
        if rows > self.remaining {
            return Err(Stop::Budget);
        }
        Ok(rows)
    }

    /// Adds the coefficients of one polynomial congruence as independent
    /// scalar rows. At infinity use the reversed numerator coordinates.
    fn constrain(
        &mut self,
        p: &[F::Value],
        order: usize,
        scales: [&[F::Value]; 2],
        reciprocal: bool,
    ) -> Result<(), Stop> {
        if order == 0
            || scales
                .iter()
                .zip(self.lengths)
                .all(|(scale, size)| scale.is_empty() || size == 0)
        {
            return Ok(());
        }
        let polynomials = Polynomials(self.field);
        let row_count = self.check_block(p, order)?;
        let modulus = polynomials.pow(p, order);
        self.remaining -= row_count;
        let offset = self.equations.len();
        let total = offset.checked_add(row_count).ok_or(Stop::Budget)?;
        self.equations
            .try_reserve(row_count)
            .map_err(|_| Stop::Budget)?;
        self.equations.resize_with(total, Vec::new);
        for (coordinate, scale) in scales.into_iter().enumerate() {
            if scale.is_empty() {
                continue;
            }
            let start = if coordinate == 0 {
                0
            } else {
                self.lengths[0]
            };
            let length = self.lengths[coordinate];
            let mut value = polynomials.rem(scale, &modulus).ok_or(Stop::Arithmetic)?;
            for exponent in 0..length {
                if exponent.is_multiple_of(32) {
                    checkpoint()?;
                }
                let index = start
                    + if reciprocal {
                        length - exponent - 1
                    } else {
                        exponent
                    };
                for (row, coefficient) in value.iter().enumerate() {
                    if self.field.is_zero(coefficient) {
                        continue;
                    }
                    self.remaining = self.remaining.checked_sub(1).ok_or(Stop::Budget)?;
                    self.equations
                        .get_mut(offset + row)
                        .ok_or(Stop::Arithmetic)?
                        .push((index, coefficient.clone()));
                }
                if exponent + 1 < length {
                    multiply_by_x(self.field, &mut value, &modulus);
                }
            }
        }
        if reciprocal {
            for row in &mut self.equations[offset..] {
                row.sort_unstable_by_key(|&(column, _)| column);
            }
        }
        Ok(())
    }

    pub(super) fn finish(
        self,
        cols: usize,
    ) -> SparseMat<F::Value> {
        SparseMat {
            rows: self.equations.len(),
            cols,
            data: self.equations,
        }
    }
}

/// Multiplies the reduced vector by x modulo a monic polynomial.
fn multiply_by_x<F: Coefficients>(
    field: &F,
    value: &mut Vec<F::Value>,
    modulus: &[F::Value],
) {
    if value.is_empty() {
        return;
    }
    value.insert(0, field.embed(Q::zero()));
    if value.len() == modulus.len()
        && let Some(leading) = value.pop()
    {
        for (coefficient, correction) in value.iter_mut().zip(modulus) {
            *coefficient = field.sub(coefficient, &field.mul(&leading, correction));
        }
        trim(field, value);
    }
}
