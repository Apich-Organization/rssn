//! Exact coefficient fields for the shared divisor-space solver.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by explicit polynomial dimensions"
)]

use std::fmt::Debug;

use num_bigint::BigInt;
use num_traits::One;
use num_traits::Zero;

use crate::kernels::sparse_exact::Domain;
use crate::rules::poly::univariate as poly;

use super::Q;
use super::Stop;
use super::checkpoint;

type QuotientRemainder<C> = (Vec<C>, Vec<C>);

pub(super) trait Coefficients {
    type Value: Clone + Debug + Eq;

    fn embed(
        &self,
        value: Q,
    ) -> Self::Value;
    fn admits(
        &self,
        value: &Self::Value,
    ) -> bool;
    fn is_zero(
        &self,
        value: &Self::Value,
    ) -> bool;
    fn add(
        &self,
        left: &Self::Value,
        right: &Self::Value,
    ) -> Self::Value;
    fn sub(
        &self,
        left: &Self::Value,
        right: &Self::Value,
    ) -> Self::Value;
    fn mul(
        &self,
        left: &Self::Value,
        right: &Self::Value,
    ) -> Self::Value;
    fn inverse(
        &self,
        value: &Self::Value,
    ) -> Option<Self::Value>;

    fn multiply_polynomials(
        &self,
        left: &[Self::Value],
        right: &[Self::Value],
    ) -> Vec<Self::Value> {
        if left.is_empty() || right.is_empty() {
            return Vec::new();
        }
        let mut result = vec![self.embed(Q::zero()); left.len() + right.len() - 1];
        for (index, l) in left.iter().enumerate().filter(|(_, l)| !self.is_zero(l)) {
            for (slot, r) in result[index..].iter_mut().zip(right) {
                if !self.is_zero(r) {
                    *slot = self.add(slot, &self.mul(l, r));
                }
            }
        }
        trim(self, &mut result);
        result
    }

    fn divide_polynomials(
        &self,
        left: &[Self::Value],
        right: &[Self::Value],
    ) -> Option<QuotientRemainder<Self::Value>> {
        let mut remainder = left.to_vec();
        trim(self, &mut remainder);
        let leading = right.last()?;
        if self.is_zero(leading) {
            return None;
        }
        if remainder.len() < right.len() {
            return Some((Vec::new(), remainder));
        }
        let one = self.embed(Q::one());
        let inverse = if leading == &one {
            one
        } else {
            self.inverse(leading)?
        };
        let mut quotient = vec![self.embed(Q::zero()); remainder.len() - right.len() + 1];
        while remainder.len() >= right.len() {
            let shift = remainder.len() - right.len();
            let scale = self.mul(remainder.last()?, &inverse);
            for (slot, coefficient) in remainder[shift..].iter_mut().zip(right) {
                *slot = self.sub(slot, &self.mul(&scale, coefficient));
            }
            quotient[shift] = scale;
            trim(self, &mut remainder);
        }
        Some((quotient, remainder))
    }

    fn gcd_polynomials(
        &self,
        a: &[Self::Value],
        b: &[Self::Value],
    ) -> Option<Vec<Self::Value>> {
        let mut a = a.to_vec();
        let mut b = b.to_vec();
        trim(self, &mut a);
        trim(self, &mut b);
        while !b.is_empty() {
            let rest = self.divide_polynomials(&a, &b)?.1;
            (a, b) = (b, rest);
        }
        if let Some(leading) = a.last() {
            let inverse = self.inverse(leading)?;
            for coefficient in &mut a {
                *coefficient = self.mul(coefficient, &inverse);
            }
        }
        Some(a)
    }

    fn support_polynomial(
        &self,
        p: &[Self::Value],
    ) -> Result<bool, Stop>;
}

/// The exact rational backend continues to use the existing polynomial kernel.
pub(super) struct Rational;

impl Coefficients for Rational {
    type Value = Q;

    fn embed(
        &self,
        value: Q,
    ) -> Q {
        value
    }

    fn admits(
        &self,
        value: &Q,
    ) -> bool {
        value.denom() > &BigInt::zero()
    }

    fn is_zero(
        &self,
        value: &Q,
    ) -> bool {
        value.is_zero()
    }

    fn add(
        &self,
        left: &Q,
        right: &Q,
    ) -> Q {
        left + right
    }

    fn sub(
        &self,
        left: &Q,
        right: &Q,
    ) -> Q {
        left - right
    }

    fn mul(
        &self,
        left: &Q,
        right: &Q,
    ) -> Q {
        left * right
    }

    fn inverse(
        &self,
        value: &Q,
    ) -> Option<Q> {
        (!value.is_zero()).then(|| value.recip())
    }

    fn multiply_polynomials(
        &self,
        left: &[Q],
        right: &[Q],
    ) -> Vec<Q> {
        poly::mul(left, right)
    }

    fn divide_polynomials(
        &self,
        left: &[Q],
        right: &[Q],
    ) -> Option<(Vec<Q>, Vec<Q>)> {
        poly::divrem(left, right)
    }

    fn gcd_polynomials(
        &self,
        a: &[Q],
        b: &[Q],
    ) -> Option<Vec<Q>> {
        Some(poly::gcd(a, b))
    }

    fn support_polynomial(
        &self,
        p: &[Q],
    ) -> Result<bool, Stop> {
        let checked = poly::factor_checked(p);
        checkpoint()?;
        Ok(
            matches!(checked.as_ref(), Some((_, factors)) if matches!(factors.as_slice(), [(factor, 1)] if factor.len() == p.len())),
        )
    }
}

/// Represents a constant in the admitted power basis. Coefficients are
/// canonical ascending rational coordinates.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct Number(Vec<Q>);

impl Number {
    /// Coordinates in the number field's power basis.
    pub(in super::super) fn coordinates(&self) -> &[Q] {
        &self.0
    }
}

/// A monic integral primitive presentation of an effective number field.
/// The trusted constructor checks irreducibility over the rationals.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct NumberField {
    generator: Vec<BigInt>,
    modulus: Vec<Q>,
}

impl NumberField {
    /// Admits ascending integral coefficients of the primitive generator.
    pub(in super::super) fn new(generator: Vec<BigInt>) -> Result<Self, Stop> {
        checkpoint()?;
        if generator.len() < 2 || !generator.last().is_some_and(One::is_one) {
            return Err(Stop::Unsupported);
        }
        let modulus: Vec<_> = generator.iter().cloned().map(Q::from_integer).collect();
        let checked = poly::factor_checked(&modulus);
        checkpoint()?;
        if !matches!(checked.as_ref(), Some((_, factors)) if matches!(factors.as_slice(), [(factor, 1)] if factor == &generator))
        {
            return Err(Stop::Unsupported);
        }
        Ok(Self { generator, modulus })
    }

    /// The exact generator polynomial, suitable for the Jacobian model.
    pub(in super::super) fn generator(&self) -> &[BigInt] {
        &self.generator
    }

    /// Reads an ascending expression in the generator and reduces it.
    pub(in super::super) fn constant(
        &self,
        coefficients: &[Q],
    ) -> Result<Number, Stop> {
        if coefficients.iter().any(|q| !Rational.admits(q)) {
            return Err(Stop::Unsupported);
        }
        let canonical = coefficients
            .iter()
            .map(|q| Q::new(q.numer().clone(), q.denom().clone()))
            .collect();
        Ok(self.reduce(canonical))
    }

    fn reduce(
        &self,
        mut poly: Vec<Q>,
    ) -> Number {
        let degree = self.modulus.len() - 1;
        while poly.len() > degree {
            let Some(leading) = poly.pop() else {
                break;
            };
            if !leading.is_zero() {
                let offset = poly.len() - degree;
                for (slot, coefficient) in poly[offset..].iter_mut().zip(&self.modulus) {
                    *slot -= &leading * coefficient;
                }
            }
        }
        trim(&Rational, &mut poly);
        Number(poly)
    }
}

impl Coefficients for NumberField {
    type Value = Number;

    fn embed(
        &self,
        value: Q,
    ) -> Number {
        if value.is_zero() {
            Number(Vec::new())
        } else {
            Number(vec![value])
        }
    }

    fn admits(
        &self,
        value: &Number,
    ) -> bool {
        value.0.len() < self.modulus.len()
    }

    fn is_zero(
        &self,
        value: &Number,
    ) -> bool {
        value.0.is_empty()
    }

    fn add(
        &self,
        left: &Number,
        right: &Number,
    ) -> Number {
        Number(poly::add(&left.0, &right.0))
    }

    fn sub(
        &self,
        left: &Number,
        right: &Number,
    ) -> Number {
        Number(poly::sub(&left.0, &right.0))
    }

    fn mul(
        &self,
        left: &Number,
        right: &Number,
    ) -> Number {
        self.reduce(poly::mul(&left.0, &right.0))
    }

    fn inverse(
        &self,
        value: &Number,
    ) -> Option<Number> {
        if let [constant] = value.0.as_slice() {
            return (!constant.is_zero()).then(|| Number(vec![constant.recip()]));
        }
        Polynomials(&Rational)
            .inverse(&value.0, &self.modulus)
            .map(Number)
    }

    fn support_polynomial(
        &self,
        p: &[Number],
    ) -> Result<bool, Stop> {
        let polynomial = Polynomials(self);
        let derivative = polynomial.derivative(p);
        Ok(polynomial
            .gcd(p, &derivative)
            .ok_or(Stop::Arithmetic)?
            .len()
            == 1)
    }
}

/// Adapter for exact sparse elimination over either admitted field.
pub(super) struct Linear<'a, F>(pub(super) &'a F);

impl<F: Coefficients> Domain for Linear<'_, F> {
    type E = F::Value;

    fn zero(&mut self) -> Self::E {
        self.0.embed(Q::zero())
    }

    fn one(&mut self) -> Self::E {
        self.0.embed(Q::one())
    }

    fn is_zero(
        &mut self,
        value: &Self::E,
    ) -> bool {
        self.0.is_zero(value)
    }

    fn add(
        &mut self,
        left: &Self::E,
        right: &Self::E,
    ) -> Self::E {
        self.0.add(left, right)
    }

    fn sub(
        &mut self,
        left: &Self::E,
        right: &Self::E,
    ) -> Self::E {
        self.0.sub(left, right)
    }

    fn mul(
        &mut self,
        left: &Self::E,
        right: &Self::E,
    ) -> Self::E {
        self.0.mul(left, right)
    }

    fn div(
        &mut self,
        left: &Self::E,
        right: &Self::E,
    ) -> Option<Self::E> {
        Some(self.0.mul(left, &self.0.inverse(right)?))
    }
}

pub(super) struct Polynomials<'a, F>(pub(super) &'a F);

impl<F: Coefficients> Polynomials<'_, F> {
    pub(super) fn mul(
        &self,
        a: &[F::Value],
        b: &[F::Value],
    ) -> Vec<F::Value> {
        self.0.multiply_polynomials(a, b)
    }

    pub(super) fn rem(
        &self,
        a: &[F::Value],
        modulus: &[F::Value],
    ) -> Option<Vec<F::Value>> {
        Some(self.0.divide_polynomials(a, modulus)?.1)
    }

    pub(super) fn div_exact(
        &self,
        a: &[F::Value],
        b: &[F::Value],
    ) -> Option<Vec<F::Value>> {
        let (quotient, remainder) = self.0.divide_polynomials(a, b)?;
        remainder.is_empty().then_some(quotient)
    }

    pub(super) fn sub(
        &self,
        a: &[F::Value],
        b: &[F::Value],
    ) -> Vec<F::Value> {
        let field = self.0;
        let mut value = a.to_vec();
        value.resize_with(a.len().max(b.len()), || field.embed(Q::zero()));
        for (slot, provided) in value.iter_mut().zip(b) {
            *slot = field.sub(slot, provided);
        }
        trim(field, &mut value);
        value
    }

    pub(super) fn neg(
        &self,
        a: &[F::Value],
    ) -> Vec<F::Value> {
        let zero = self.0.embed(Q::zero());
        a.iter().map(|v| self.0.sub(&zero, v)).collect()
    }

    pub(super) fn derivative(
        &self,
        a: &[F::Value],
    ) -> Vec<F::Value> {
        a.iter()
            .enumerate()
            .skip(1)
            .map(|(i, v)| self.0.mul(v, &self.0.embed(Q::from_integer(i.into()))))
            .collect()
    }

    pub(super) fn gcd(
        &self,
        a: &[F::Value],
        b: &[F::Value],
    ) -> Option<Vec<F::Value>> {
        self.0.gcd_polynomials(a, b)
    }

    pub(super) fn pow(
        &self,
        input: &[F::Value],
        mut exponent: usize,
    ) -> Vec<F::Value> {
        let mut result = vec![self.0.embed(Q::one())];
        let mut power = input.to_vec();
        while exponent != 0 {
            if exponent & 1 == 1 {
                result = self.mul(&result, &power);
            }
            exponent >>= 1;
            if exponent != 0 {
                power = self.mul(&power, &power);
            }
        }
        result
    }

    pub(super) fn inverse(
        &self,
        a: &[F::Value],
        modulus: &[F::Value],
    ) -> Option<Vec<F::Value>> {
        let mut current = modulus.to_vec();
        let mut next = self.rem(a, modulus)?;
        let mut bezout = Vec::new();
        let mut next_bezout = vec![self.0.embed(Q::one())];
        loop {
            let (quotient, rest) = match next.as_slice() {
                | [] => return None,
                | [constant] => {
                    let scale = self.0.inverse(constant)?;
                    for value in &mut next_bezout {
                        *value = self.0.mul(value, &scale);
                    }
                    return self.rem(&next_bezout, modulus);
                },
                | _ => self.0.divide_polynomials(&current, &next)?,
            };
            let remainder_bezout = self.sub(&bezout, &self.mul(&quotient, &next_bezout));
            (current, next) = (next, rest);
            (bezout, next_bezout) = (next_bezout, remainder_bezout);
        }
    }
}

pub(super) fn trim<F: Coefficients + ?Sized>(
    field: &F,
    value: &mut Vec<F::Value>,
) {
    while value
        .last()
        .is_some_and(|coefficient| field.is_zero(coefficient))
    {
        value.pop();
    }
}
