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

/// Solves the Coupled Real RDE:
/// `(D(u) + a*u - eta' * v, D(v) + a*v + eta' * u) = (f, g)`
/// over an arbitrary recursive/algebraic base field.
pub(super) fn solve_coupled_real_rde(
    base: &Field,
    a: &Value,
    eta_prime: &Value,
    f: &Value,
    g: &Value,
) -> Exact<Option<(Value, Value)>> {
    super::system::solve_coupled(base, a, eta_prime, f, g)
}

/// Bronstein special reduction at `p = 1 + t^2` in a real tangent layer
/// (`t' = rate * (1 + t^2)`). Reduces every `(1 + t^2)^m` pole (`m >= 1`)
/// via the Coupled Real RDE over the base field.
pub(super) fn reduce_tangent_special(
    field: &Field,
    source: &Value,
) -> Exact<Option<Reduction>> {
    let super::Layer::RationalFunction {
        base,
        rate,
        kind: super::Monomial::Tangent,
        ..
    } = field.0.as_ref()
    else {
        return Ok(None);
    };
    field.check(source)?;
    let p = vec![Value::one(), Value::zero(), Value::one()];
    let (num, den) = fraction_coordinates(source, field);
    let mut cofactor = den;
    let mut powers = vec![vec![Value::one()]];
    while let Some(quotient) = poly::exact_div(&cofactor, &p) {
        cofactor = quotient;
        powers.push(poly::mul(powers.last().ok_or(FieldError::Arithmetic)?, &p));
    }
    if powers.len() <= 1 {
        return Ok(None);
    }
    let special_den = powers.last().ok_or(FieldError::Arithmetic)?.clone();
    let (_, proper) =
        poly::divrem(&num, &poly::mul(&cofactor, &special_den)).ok_or(FieldError::Arithmetic)?;
    let inv_cofactor = poly::inverse_mod(&cofactor, &special_den).ok_or(FieldError::Arithmetic)?;
    let special_num = poly::divrem(&poly::mul(&proper, &inv_cofactor), &special_den)
        .ok_or(FieldError::Arithmetic)?
        .1;
    let mut special = field.fraction(special_num, special_den)?;
    let mut remainder = source.difference(&special)?;
    let mut exact = Value::zero();
    for (order, power) in powers.iter().enumerate().skip(1).rev() {
        checkpoint()?;
        let (s_num, s_den) = fraction_coordinates(&special, field);
        let Some(scale) = poly::exact_div(power, &s_den) else {
            continue;
        };
        let up = poly::mul(&s_num, &scale);
        let residue = normal::remainder_mod(&up, &p)?;
        if residue.is_empty() {
            continue;
        }
        let f = residue.first().cloned().unwrap_or_else(Value::zero);
        let g = residue.get(1).cloned().unwrap_or_else(Value::zero);
        let weight = Value::from_q(&super::Q::from_integer(
            (-2 * i64::try_from(order).map_err(|_| FieldError::Arithmetic)?).into(),
        ));
        let phase = rate.product(&weight)?;
        let Some((u, v)) = solve_coupled_real_rde(base, &Value::zero(), &phase, &f, &g)? else {
            remainder = remainder.sum(&special)?;
            if exact.is_zero() {
                return Ok(None);
            }
            return Ok(Some(Reduction { exact, remainder }));
        };
        let term = field.fraction(vec![u, v], power.clone())?;
        special = special.difference(&term.differential()?)?;
        exact = exact.sum(&term)?;
    }
    remainder = remainder.sum(&special)?;
    if exact.is_zero() {
        return Ok(None);
    }
    if exact.differential()?.sum(&remainder)? != *source {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(Reduction { exact, remainder }))
}

/// Computes normal/special pole order and infinity degree bounds for
/// `(D + a)y = f` (and coupled systems) over a rational-function layer,
/// accounting for cancellation when `res_P(a)` is a positive integer.
#[allow(dead_code, reason = "retained for diagnostics, verification, or tests")]
pub(super) fn normal_and_special_bounds(
    field: &Field,
    multiplier: &Value,
    rhs: &Value,
) -> Exact<(usize, usize)> {
    field.check(multiplier)?;
    field.check(rhs)?;
    let (_, a_den) = fraction_coordinates(multiplier, field);
    let (_, b_den) = fraction_coordinates(rhs, field);
    let rate = field.alpha_derivative()?;
    let mut normal_order = 0usize;
    let mut special_order = 0usize;
    for (block, order) in normal::square_free(&b_den)? {
        let slope = differential_polynomial(&block, &rate)?;
        let special = normal::gcd(&block, &slope)?;
        let ordinary = normal::divide(&block, &special)?;
        if ordinary.len() > 1 {
            let a_pole = normal::gcd(&ordinary, &a_den)?.len() > 1;
            let bound = if a_pole {
                order as usize
            } else {
                (order as usize).saturating_sub(1)
            };
            normal_order = normal_order.max(bound);
        }
        if special.len() > 1 {
            special_order = special_order.max(order as usize);
        }
    }
    let (a_num, a_den_poly) = fraction_coordinates(multiplier, field);
    let (b_num, b_den_poly) = fraction_coordinates(rhs, field);
    let deg_a = a_num.len().saturating_sub(a_den_poly.len());
    let deg_b = b_num.len().saturating_sub(b_den_poly.len());
    let inf_bound = deg_b.saturating_sub(deg_a).max(deg_b + 1);
    Ok((normal_order.max(special_order), inf_bound))
}
