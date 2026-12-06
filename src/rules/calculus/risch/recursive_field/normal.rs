//! Normal finite-pole reduction over a recursive rational-function layer.

use super::Exact;
use super::FieldError;
use super::Form;
use super::Polynomial;
use super::Value;
use super::arithmetic::differential_polynomial;
use super::check_polynomial;
use super::checkpoint;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::poly;

pub(in super::super) struct NormalReduction {
    pub(in super::super) exact: Value,
    pub(in super::super) remainder: Value,
    /// A finite residue is A/(Dp) in the separable quotient K[t]/p.
    pub(in super::super) poles: Vec<NormalPole>,
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub(in super::super) struct NormalPole {
    pub(in super::super) factor: Polynomial,
    pub(in super::super) numerator: Polynomial,
    pub(in super::super) residue: Polynomial,
}

impl NormalReduction {
    #[allow(
        dead_code,
        reason = "certificate verification helper for NormalReduction"
    )]
    pub(in super::super) fn check(
        &self,
        source: &Value,
    ) -> Exact<bool> {
        self.check_rde(source, &Value::zero())
    }

    fn check_rde(
        &self,
        source: &Value,
        multiplier: &Value,
    ) -> Exact<bool> {
        Ok(self
            .exact
            .differential()?
            .sum(&multiplier.product(&self.exact)?)?
            .sum(&self.remainder)?
            == *source)
    }
}

/// Reduces every finite normal high pole. Special poles are retained for
/// the monomial-specific solver. All derivatives include those of the
/// coefficients in the lower field.
pub(in super::super) fn reduce(source: &Value) -> Exact<Option<NormalReduction>> {
    reduce_twisted(source, &Value::zero())
}

/// Removes the uniquely forced principal terms of `(D+a)y=f` at normal
/// finite places when `a` belongs to the lower field. The `a*y` term has
/// lower order than `Dy` there but must appear in all subsequent steps.
pub(super) fn reduce_twisted(
    source: &Value,
    multiplier: &Value,
) -> Exact<Option<NormalReduction>> {
    source.ensure_finished()?;
    let Form::Fraction {
        field,
        numerator,
        denominator,
    } = &source.0
    else {
        return Ok(None);
    };
    if denominator.len() == 1 {
        return Ok(None);
    }
    let base = field.base().ok_or(FieldError::PresentationMismatch)?;
    base.check(multiplier)?;
    let generator_rate = field.alpha_derivative()?;
    let (polynomial, proper) =
        poly::divrem(numerator, denominator).ok_or(FieldError::Arithmetic)?;
    let mut remainder = field.fraction(polynomial, vec![Value::one()])?;
    let mut exact = Value::zero();
    let mut poles = Vec::new();
    for (part, order) in square_free(denominator)? {
        let slope = differential_polynomial(&part, &generator_rate)?;
        let special = gcd(&part, &slope)?;
        let normal = divide(&part, &special)?;
        if special.len() > 1 {
            let power = power(&special, order)?;
            let component = component(&proper, denominator, &power)?;
            remainder = remainder.sum(&field.fraction(component, power)?)?;
        }
        if normal.len() <= 1 {
            continue;
        }
        let normal_slope = differential_polynomial(&normal, &generator_rate)?;
        let inverse = poly::inverse_mod(&normal_slope, &normal).ok_or(FieldError::Arithmetic)?;
        let mut part = component(&proper, denominator, &power(&normal, order)?)?;
        for order in (2..=order).rev() {
            checkpoint()?;
            let p = Value::from_q(&Q::from_integer((order - 1).into()));
            // Cancel the highest Laurent coefficient in K[t]/p.
            let candidate = poly::scale(&poly::mul(&part, &inverse), &p.reciprocal()?.neg());
            let lift = remainder_mod(&candidate, &normal)?;
            let slope = differential_polynomial(&lift, &generator_rate)?;
            let lift_slope = poly::add(&slope, &poly::scale(&lift, multiplier));
            check_polynomial(&lift_slope)?;
            let derivative_numerator = poly::sub(
                &poly::mul(&lift_slope, &normal),
                &poly::scale(&poly::mul(&lift, &normal_slope), &p),
            );
            part = divide(&poly::sub(&part, &derivative_numerator), &normal)?;
            exact = exact.sum(&field.fraction(lift, power(&normal, order - 1)?)?)?;
        }
        let residue = remainder_mod(&poly::mul(&part, &inverse), &normal)?;
        remainder = remainder.sum(&field.fraction(part.clone(), normal.clone())?)?;
        poles.push(NormalPole {
            factor: normal,
            numerator: part,
            residue,
        });
    }
    let result = NormalReduction {
        exact,
        remainder,
        poles,
    };
    if !result.check_rde(source, multiplier)? {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(result))
}

/// Newton--Yun square-free decomposition without factoring over the lower
/// field. The returned factors are monic, coprime across multiplicities.
pub(super) fn square_free(polynomial: &[Value]) -> Exact<Vec<(Polynomial, u32)>> {
    check_polynomial(polynomial)?;
    let cache = polynomial
        .iter()
        .find_map(Value::field)
        .and_then(super::Field::cache);
    if let Some(cache) = cache
        && let Ok(guard) = cache.lock()
        && let Some(hit) = guard.get_sqfree(polynomial)?
    {
        return Ok(hit);
    }
    let lead = polynomial
        .last()
        .ok_or(FieldError::InvalidRelation)?
        .reciprocal()?;
    let scaled = poly::scale(polynomial, &lead);
    check_polynomial(&scaled)?;
    let repeated = gcd(&scaled, &poly::formal_derivative(&scaled))?;
    let mut rest = divide(&scaled, &repeated)?;
    let mut repeated = repeated;
    let mut result = Vec::new();
    let mut order = 1u32;
    while rest.len() > 1 {
        checkpoint()?;
        let overlap = gcd(&rest, &repeated)?;
        let factor = divide(&rest, &overlap)?;
        if factor.len() > 1 {
            result.push((factor, order));
        }
        rest = overlap;
        repeated = divide(&repeated, &rest)?;
        order = order.checked_add(1).ok_or(FieldError::Arithmetic)?;
    }
    if repeated.len() != 1 {
        return Err(FieldError::Arithmetic);
    }
    if let Some(cache) = cache
        && let Ok(mut guard) = cache.lock()
    {
        let _ = guard.insert_sqfree(polynomial.to_vec(), result.clone());
    }
    Ok(result)
}

pub(super) fn gcd(
    left: &[Value],
    right: &[Value],
) -> Exact<Polynomial> {
    check_polynomial(left)?;
    check_polynomial(right)?;
    let cache = left
        .iter()
        .chain(right.iter())
        .find_map(Value::field)
        .and_then(super::Field::cache);
    if let Some(cache) = cache
        && let Ok(guard) = cache.lock()
        && let Some(hit) = guard.get_gcd(left, right)?
    {
        return Ok(hit);
    }
    let gcd = poly::checked_gcd(left, right).ok_or(FieldError::Arithmetic)?;
    check_polynomial(&gcd)?;
    if let Some(cache) = cache
        && let Ok(mut guard) = cache.lock()
    {
        let _ = guard.insert_gcd(left.to_vec(), right.to_vec(), gcd.clone());
    }
    Ok(gcd)
}

pub(super) fn divide(
    left: &[Value],
    right: &[Value],
) -> Exact<Polynomial> {
    let value = poly::exact_div(left, right).ok_or(FieldError::Arithmetic)?;
    check_polynomial(&value)?;
    Ok(value)
}

pub(super) fn remainder_mod(
    left: &[Value],
    right: &[Value],
) -> Exact<Polynomial> {
    let value = poly::divrem(left, right).ok_or(FieldError::Arithmetic)?.1;
    check_polynomial(&value)?;
    Ok(value)
}

pub(super) fn power(
    polynomial: &[Value],
    mut order: u32,
) -> Exact<Polynomial> {
    let mut result = vec![Value::one()];
    let mut base = polynomial.to_vec();
    while order > 0 {
        if order & 1 == 1 {
            result = poly::mul(&result, &base);
            check_polynomial(&result)?;
        }
        order >>= 1;
        if order > 0 {
            base = poly::mul(&base, &base);
            check_polynomial(&base)?;
        }
    }
    Ok(result)
}

pub(super) fn component(
    numerator: &[Value],
    denominator: &[Value],
    power: &[Value],
) -> Exact<Polynomial> {
    let cofactor = divide(denominator, power)?;
    let inverse = poly::inverse_mod(&cofactor, power).ok_or(FieldError::Arithmetic)?;
    remainder_mod(&poly::mul(numerator, &inverse), power)
}
