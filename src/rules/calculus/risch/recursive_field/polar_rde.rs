//! Normal finite principal parts for a first-order differential equation.
//! A multiplier with only simple poles at normal places preserves the
//! descending pole order. The leading residue determines each local step.

use super::Exact;
use super::Field;
use super::FieldError;
use super::Value;
use super::arithmetic::differential_polynomial;
use super::arithmetic::fraction_coordinates;
use super::check_polynomial;
use super::checkpoint;
use super::normal;
use super::poly;
use crate::rules::calculus::risch::elem::Coeff;

pub(super) struct Reduction {
    pub(super) exact: Value,
    pub(super) remainder: Value,
}

/// The exact principal reduction may introduce simple poles at another
/// normal place of the multiplier. It cannot introduce a higher pole
/// there, so all higher poles are enumerated once from the source.
pub(super) fn reduce_simple_multiplier(
    field: &Field,
    multiplier: &Value,
    source: &Value,
) -> Exact<Option<Reduction>> {
    field.check(source)?;
    field.check(multiplier)?;
    let (a_num, a_den) = fraction_coordinates(multiplier, field);
    let (_, source_den) = fraction_coordinates(source, field);
    let rate = field.alpha_derivative()?;
    for (block, order) in normal::square_free(&a_den)? {
        if order <= 1 {
            continue;
        }
        let slope = differential_polynomial(&block, &rate)?;
        let special = normal::gcd(&block, &slope)?;
        if special != block {
            return Ok(None);
        }
    }
    let mut exact = Value::zero();
    let mut remainder = source.clone();
    for (block, order) in normal::square_free(&source_den)? {
        if order <= 1 {
            continue;
        }
        let slope = differential_polynomial(&block, &rate)?;
        let special = normal::gcd(&block, &slope)?;
        let ordinary = normal::divide(&block, &special)?;
        if ordinary.len() <= 1 {
            continue;
        }
        // Separating common and disjoint factors avoids any assumption
        // that the residue of the multiplier is uniform on the block.
        let common = normal::gcd(&ordinary, &a_den)?;
        let disjoint = normal::divide(&ordinary, &common)?;
        for (factor, a_pole) in [(common, true), (disjoint, false)] {
            if factor.len() <= 1 {
                continue;
            }
            let slope = differential_polynomial(&factor, &rate)?;
            let a_residue = if a_pole {
                normal::component(&a_num, &a_den, &factor)?
            } else {
                Vec::new()
            };
            for order in (2..=order).rev() {
                checkpoint()?;
                let power = normal::power(&factor, order)?;
                let (numerator, denominator) = fraction_coordinates(&remainder, field);
                // Cancellation may remove the current high pole on
                // some components of this square-free block.
                let shared = normal::gcd(&denominator, &power)?;
                let extend = normal::divide(&power, &shared)?;
                let denominator = poly::mul(&denominator, &extend);
                let numerator = poly::mul(&numerator, &extend);
                let leading = normal::component(&numerator, &denominator, &power)?;
                let local = normal::remainder_mod(&leading, &factor)?;
                if local.is_empty() {
                    continue;
                }
                let multiplicity = Value::from_q(&super::Q::from_integer((order - 1).into()));
                let coefficient = poly::sub(&a_residue, &poly::scale(&slope, &multiplicity));
                check_polynomial(&coefficient)?;
                let Some(inverse) = poly::inverse_mod(&coefficient, &factor) else {
                    return Ok(None);
                };
                let lift = normal::remainder_mod(&poly::mul(&local, &inverse), &factor)?;
                let principal = field.fraction(lift, normal::power(&factor, order - 1)?)?;
                remainder = remainder.difference(&apply(multiplier, &principal)?)?;
                exact = exact.sum(&principal)?;
            }
        }
    }
    if exact.is_zero() {
        return Ok(None);
    }
    if apply(multiplier, &exact)?.sum(&remainder)? != *source {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(Reduction { exact, remainder }))
}

fn apply(
    multiplier: &Value,
    value: &Value,
) -> Exact<Value> {
    value.differential()?.sum(&multiplier.product(value)?)
}
