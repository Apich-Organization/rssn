//! Exact rational coordinates for algebraic curves with an equation
//! linear in x. For A(Y)x+B(Y)=0 with coprime A and B,
//! the function field is Q(Y), with x=-B(Y)/A(Y).

use super::Element;
use super::Q;
use super::rational_rde;
use super::tower_rde;
use crate::rules::calculus::algebraic_field as rational;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::poly::univariate;

const MAX_DEGREE: usize = 192;

pub(super) fn projection(polynomial: &[Elem]) -> Option<Frac> {
    let coefficients = polynomial
        .iter()
        .map(tower_rde::as_fraction)
        .collect::<Option<Vec<_>>>()?;
    let common = coefficients
        .iter()
        .try_fold(vec![Q::one()], |common, part| {
            let next = rational_rde::lcm(&common, &part.den).ok()?;
            (next.len().saturating_sub(1) <= MAX_DEGREE).then_some(next)
        })?;
    let cleared = coefficients
        .iter()
        .map(|f| {
            Some(univariate::mul(
                &f.num,
                &rational::div_exact(&common, &f.den)?,
            ))
        })
        .collect::<Option<Vec<_>>>()?;
    let shared = cleared
        .iter()
        .fold(Vec::new(), |gcd, p| univariate::gcd(&gcd, p));
    let primitive = cleared
        .iter()
        .map(|part| rational::div_exact(part, &shared))
        .collect::<Option<Vec<_>>>()?;
    if primitive.iter().map(Vec::len).max()? != 2 {
        return None;
    }
    let at_power = |power| {
        super::poly::trim(
            primitive
                .iter()
                .map(|p| p.get(power).cloned().unwrap_or_else(Q::zero))
                .collect::<Vec<_>>(),
        )
    };
    let a = at_power(1);
    let b = at_power(0);
    if univariate::degree(&univariate::gcd(&a, &b))? != 0 {
        return None;
    }
    let coordinate = Frac::new(&rational::neg(&b), &a)?;
    (!coordinate.derivative()?.is_zero()).then_some(coordinate)
}

pub(super) fn coefficient(
    value: &Element,
    projection: &Frac,
) -> Option<Frac> {
    let y = Frac::polynomial(&[Q::zero(), Q::one()]);
    let at = |polynomial: &[Q]| {
        polynomial.iter().rev().try_fold(Frac::zero(), |sum, term| {
            bounded(sum.mul(projection)?.add(&Frac::constant(term.clone())))
        })
    };
    value.0.iter().rev().try_fold(Frac::zero(), |sum, value| {
        let value = tower_rde::as_fraction(value)?;
        let coordinate = at(&value.num)?.div(&at(&value.den)?)?;
        bounded(sum.mul(&y)?.add(&coordinate))
    })
}

pub(super) fn density(
    value: &Element,
    projection: &Frac,
    jacobian: &Frac,
) -> Option<Frac> {
    bounded(coefficient(value, projection)?.mul(jacobian))
}

fn bounded(value: Option<Frac>) -> Option<Frac> {
    let value = value?;
    (value.num.len().max(value.den.len()).saturating_sub(1) <= MAX_DEGREE).then_some(value)
}
