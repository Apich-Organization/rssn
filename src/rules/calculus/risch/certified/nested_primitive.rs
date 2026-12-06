//! A primitive extension of a certified rational monomial field.
//! A negative exact-primitive test for the derivative of the new
//! generator is a trace obstruction to algebraic dependence.
//!
//! After Hermite and normal logarithmic reduction, Liouville's theorem
//! requires the positive powers to be derivatives of a polynomial in
//! the primitive. A candidate has degree at most one more than the input.
//! Each descending equation contains a free constant from the preceding
//! primitive. Limited integration decides that constant simultaneously
//! with the next primitive. For the degree-zero remainder, its last free
//! constant only changes the remainder by a multiple of the derivative
//! of the upper generator. RSSN's upper primitive generators are logs
//! and arctangents of lower-field elements, both elementary over that
//! lower field. This residual freedom cannot change elementarity.

use super::Checked;
use super::Obstruction;
use super::Scheme;
use super::normal_logarithms;
use super::spend;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::alg::Integral;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::calculus::risch::monomial_rde;
use crate::rules::calculus::risch::tangent;
use crate::rules::calculus::risch::tower::Kind;
use crate::rules::calculus::risch::tower::Tower;
use crate::rules::calculus::risch::tower_rde;

pub(super) fn integrate(
    f: &Elem,
    tower: &Tower,
    fuel: &mut usize,
) -> Checked<Integral> {
    if tower.depth() != 3 || !matches!(tower.kind(3), Kind::Log | Kind::Primitive) {
        return None;
    }
    let lower = monomial_rde::certified(tower)?;
    let (a, rate) = tower.monomial(3);
    if !a.is_zero() || monomial_rde::solve_certified(&Elem::zero(), &rate, &lower, tower)?.is_some()
    {
        return None;
    }
    let (mut exact, remainder) =
        tower_rde::normal_reduce(&Elem::zero(), f.embed(3), 3, tower, fuel)?;
    let (mut logs, polynomial) = match normal_logarithms(remainder, 3, tower)? {
        | Ok(result) => result,
        | Err(reason) => return Some(Err(reason)),
    };
    let coefficients = polynomial.polynomial_parts()?;
    let u = Elem::gen_at(3);
    let mut previous = Elem::zero_at(2);
    for (power, coefficient) in coefficients.iter().enumerate().skip(1).rev() {
        spend(fuel)?;
        let exponent = power.checked_add(1)?;
        let multiplier = rate.mul(&Elem::from_q(&Q::from_integer(-num_bigint::BigInt::from(
            exponent,
        ))));
        let b = coefficient.add(&multiplier.mul(&previous));
        let Some((primitive, constant)) = monomial_rde::limited(&b, &multiplier, &lower, tower)?
        else {
            return Some(Err(Obstruction::PrimitivePolynomial));
        };
        let term = previous.add(&Elem::from_q(&constant));
        exact = exact.add(&term.mul(&u.pow_i(i64::try_from(exponent).ok()?)?));
        previous = primitive;
    }
    exact = exact.add(&previous.mul(&u));
    let residual = coefficients
        .first()
        .cloned()
        .unwrap_or_else(Elem::zero)
        .sub(&rate.mul(&previous));
    let reduced = if let Some(lower_scheme) = Scheme::new(tower, 2) {
        lower_scheme.integrate(&residual, 2, fuel)
    } else {
        tangent::analyze(&residual, 2, tower)
    };
    let lower = match reduced {
        | Some(Ok(result)) => result,
        | Some(Err(reason)) => return Some(Err(reason)),
        | None => super::alg::integrate_level(&residual.embed(2), 2, tower)?,
    };
    exact = exact.add(&lower.rational);
    logs.extend(lower.logs);
    Some(Ok(Integral {
        rational: exact,
        logs,
    }))
}

#[cfg(test)]
mod tests {
    use super::super::alg;
    use super::*;

    #[test]
    fn lower_field_residues_determine_upper_primitive_constants() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one_at(1), Elem::zero());
        let x = Elem::gen_at(1);
        let t = Elem::gen_at(2);
        let q = x.add(&t);
        let rate = q.deriv(&tower).mul(&q.inv().unwrap());
        tower.push(Kind::Log, Elem::zero(), rate);
        let u = Elem::gen_at(3);
        let y = x.add(&Elem::one()).mul(&u.mul(&u));
        let b = y.deriv(&tower);
        let found = integrate(&b, &tower, &mut 2048).unwrap().unwrap();
        assert!(alg::verifies(&b, &found, &tower));
        assert!(matches!(
            integrate(&u.mul(&q.inv().unwrap()), &tower, &mut 2048),
            Some(Err(Obstruction::PrimitivePolynomial))
        ));
    }
}
