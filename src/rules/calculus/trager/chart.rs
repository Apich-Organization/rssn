//! Move an unramified infinity to a finite fiber for the logarithmic part.

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field as rational;
use super::super::algebraic_field::Frac;
use super::field::Element;
use super::field::Extension;

pub(super) struct Reciprocal {
    point: BigRational,
    weight: usize,
}

impl Reciprocal {
    /// Picks an ordinary nonpolar fiber for the new infinity. When the
    /// original infinity is unramified, `W=z^weight*Y` satisfies a monic
    /// radical equation nonvanishing at the new point z=0.
    pub(super) fn new(
        extension: &Extension,
        radicand: &[BigRational],
        input: &Element,
    ) -> Option<Self> {
        let degree = radicand.len().checked_sub(1)?;
        let rank = extension.degree();
        if degree == 0 || !degree.is_multiple_of(rank) {
            return None;
        }
        let (_, denominator) = input.over_common_denominator()?;
        let checks = degree.checked_add(denominator.len())?;
        let point = (0..checks)
            .map(|k| BigRational::from_integer(k.into()))
            .find(|candidate| {
                !poly::eval(radicand, candidate).is_zero()
                    && !poly::eval(&denominator, candidate).is_zero()
            })?;
        Some(Self {
            point,
            weight: degree / rank,
        })
    }

    pub(super) fn radicand(
        &self,
        polynomial: &[BigRational],
    ) -> QPoly {
        shift_reciprocal(polynomial, &self.point)
    }

    /// Pull back the one-form `f dx` along `x=point+1/z`.
    pub(super) fn pull(
        &self,
        extension: &Extension,
        input: &Element,
    ) -> Option<Element> {
        let z = [BigRational::zero(), BigRational::one()];
        let mut coefficients = Vec::new();
        for (j, coefficient) in input.coefficients().iter().enumerate() {
            if coefficient.is_zero() {
                coefficients.push(Frac::zero());
                continue;
            }
            let power = index_difference(coefficient, j.checked_mul(self.weight)?.checked_add(2)?)?;
            let numerator = rational::neg(&shift_reciprocal(&coefficient.num, &self.point));
            let denominator = shift_reciprocal(&coefficient.den, &self.point);
            coefficients.push(scale_fraction(numerator, denominator, &z, power)?);
        }
        extension.element(coefficients)
    }

    /// Substitute the original variable into a function on the new chart.
    pub(super) fn push(
        &self,
        extension: &Extension,
        input: &Element,
    ) -> Option<Element> {
        let t = [-self.point.clone(), BigRational::one()];
        let mut coefficients = Vec::new();
        for (j, coefficient) in input.coefficients().iter().enumerate() {
            if coefficient.is_zero() {
                coefficients.push(Frac::zero());
                continue;
            }
            let power = index_difference(coefficient, j.checked_mul(self.weight)?)?;
            let numerator = inverse_reciprocal(&coefficient.num, &t);
            let denominator = inverse_reciprocal(&coefficient.den, &t);
            coefficients.push(scale_fraction(numerator, denominator, &t, power)?);
        }
        extension.element(coefficients)
    }

    /// Pushes a one-form on the reciprocal chart by multiplying by dz/dx.
    pub(super) fn push_form(
        &self,
        extension: &Extension,
        input: &Element,
    ) -> Option<Element> {
        let shifted = [-self.point.clone(), BigRational::one()];
        let slope = Frac::new(&[-BigRational::one()], &poly::mul(&shifted, &shifted))?;
        extension.scale(&self.push(extension, input)?, &slope)
    }
}

fn index_difference(
    coefficient: &Frac,
    weight: usize,
) -> Option<i64> {
    let numerator = i64::try_from(coefficient.num.len()).ok()?;
    let denominator = i64::try_from(coefficient.den.len()).ok()?;
    denominator
        .checked_sub(numerator)?
        .checked_sub(i64::try_from(weight).ok()?)
}

fn scale_fraction(
    mut numerator: QPoly,
    mut denominator: QPoly,
    variable: &[BigRational],
    signed_power: i64,
) -> Option<Frac> {
    let power = rational::pow(variable, u32::try_from(signed_power.unsigned_abs()).ok()?);
    if signed_power >= 0 {
        numerator = poly::mul(&numerator, &power);
    } else {
        denominator = poly::mul(&denominator, &power);
    }
    Frac::new(&numerator, &denominator)
}

/// `z^degree * p(point+1/z)`, via homogeneous Horner evaluation.
fn shift_reciprocal(
    polynomial: &[BigRational],
    point: &BigRational,
) -> QPoly {
    let linear = [BigRational::one(), point.clone()];
    let mut output = Vec::new();
    for (power, coefficient) in polynomial.iter().rev().enumerate() {
        output = poly::mul(&output, &linear);
        if !coefficient.is_zero() {
            output.resize(power + 1, BigRational::zero());
            output[power] += coefficient;
        }
    }
    while output.last().is_some_and(Zero::is_zero) {
        output.pop();
    }
    output
}

/// `t^degree * p(1/t)`, evaluated at `t = x - point`.
fn inverse_reciprocal(
    polynomial: &[BigRational],
    t: &[BigRational],
) -> QPoly {
    polynomial.iter().fold(Vec::new(), |sum, coefficient| {
        poly::add(&poly::mul(&sum, t), std::slice::from_ref(coefficient))
    })
}
