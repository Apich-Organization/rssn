//! Differential congruence lifting in a mixed tower K(t).
//!
//! Take q = den(b), P = q y. Clearing the reduced denominator A of
//! a - Dq/q yields A DP + B P = C with polynomial coefficients.
//! There is no assumption that P is polynomial. For V dividing A and
//! B invertible modulo V, any solution regular at V has first digit
//! U = C/B mod V. Substitution P = U + V Z gives
//!
//! ```text
//!   A DZ + (B + (A/V) DV) Z = (C - A DU - B U)/V.
//! ```
//!
//! The same identity applies to special factors V dividing DV. At a
//! resonance discard the entire nonunit support by repeated gcd, keeping
//! the already determined digits. After k lifts P = R + M Z, where M is
//! the product of successive digit moduli. Reconstruct the rational P
//! directly from its congruence. An unknown denominator may contain e.g.
//! t for an exponential or 1+t² for a tangent. Only exact substitution
//! proves success. A missed branch never certifies nonexistence.

use super::Coeff;
use super::Elem;
use super::MAX_DEGREE;
use super::Tower;
use super::poly;
use super::spend;

type Polynomial = Vec<Elem>;

// A top-level coefficient may itself be a dense rational function.
// Count stored coefficients without expanding any product. The price
// of processing a divisor row also depends on the size of its pivot.
fn charge_coefficients(
    values: &[Elem],
    budget: &mut usize,
) -> Option<usize> {
    let before = *budget;
    for value in values {
        spend(budget)?;
        if let Some((num, den)) = value.parts() {
            charge_coefficients(num, budget)?;
            charge_coefficients(den, budget)?;
        }
    }
    before.checked_sub(*budget)
}

fn charge_division(
    left: &[Elem],
    right: &[Elem],
    budget: &mut usize,
) -> Option<()> {
    // Each quotient position scales the divisor by a coefficient formed
    // using the inverse leading term. Reserve the convolution work before
    // entering divrem, where even one field product can trigger nested gcds.
    let width = left.len().checked_sub(right.len())?.checked_add(1)?;
    let pivot = charge_coefficients(std::slice::from_ref(right.last()?), budget)?;
    let row = charge_coefficients(right, budget)?;
    let cost = width.checked_mul(pivot)?.checked_mul(row)?;
    if cost > *budget {
        *budget = 0;
        return None;
    }
    *budget = budget.checked_sub(cost)?;
    Some(())
}

/// Solve N = R S mod M by the extended Euclidean algorithm. If
/// deg N <= u and deg S <= v, u+v < deg M, two admissible fractions
/// coincide by cross multiplication. The first remainder of degree <= u
/// has multiplier degree <= v when u+v=deg M-1. Balance the bounds for
/// y=N/(q S), allowing deg(q) more numerator coefficients in P.
fn reconstruct(
    residue: &[Elem],
    modulus: &[Elem],
    q_degree: usize,
    budget: &mut usize,
) -> Option<(Polynomial, Polynomial)> {
    let n = poly::degree(modulus)?;
    let v = n.checked_sub(q_degree)?.checked_sub(1)? / 2;
    let u = n.checked_sub(1 + v)?;
    charge_coefficients(modulus, budget)?;
    charge_coefficients(residue, budget)?;
    let mut left = modulus.to_vec();
    let mut right = residue.to_vec();
    let mut f = Vec::new();
    let mut g = vec![Elem::one()];
    while poly::degree(&right)? > u {
        crate::cancellation::checkpoint().ok()?;
        charge_division(&left, &right, budget)?;
        let (quotient, rem) = poly::divrem(&left, &right)?;
        charge_coefficients(&rem, budget)?;
        let next = poly::sub(&f, &poly::mul(&quotient, &g));
        charge_coefficients(&next, budget)?;
        if next.iter().any(Coeff::exceeds_size_limit) {
            return None;
        }
        (left, right) = (right, rem);
        (f, g) = (g, next);
    }
    if poly::degree(&g)? > v {
        return None;
    }
    Some((right, g))
}

/// Return the largest divisor of V supported away from B. Removing
/// gcd once would retain a resonant factor of higher multiplicity.
fn regular_part(
    mut v: Polynomial,
    b: &[Elem],
    budget: &mut usize,
) -> Option<Polynomial> {
    while poly::degree(&v)? > 0 {
        spend(budget)?;
        let common = poly::checked_gcd(&v, b)?;
        if poly::degree(&common)? == 0 {
            return Some(v);
        }
        v = poly::exact_div(&v, &common)?;
    }
    Some(v)
}

pub(super) fn solve(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<Elem> {
    if level < 2 || b.is_zero() {
        return None;
    }
    let rhs = b.embed(level);
    let (num, q) = rhs.parts()?;
    let q_degree = poly::degree(q)?;
    if q_degree > MAX_DEGREE {
        return None;
    }
    let dq = poly::derivative_x(q, level, tower);
    let slope = a.sub(&Elem::ratio(level, dq, q.to_vec())?).embed(level);
    let (multiplier, operator) = slope.parts()?;
    let mut weight = multiplier.to_vec();
    let mut target = poly::mul(operator, num);
    let mut digit_base = operator.to_vec();
    let mut modulus = vec![Elem::one()];
    let mut residue = Vec::new();
    let limit = MAX_DEGREE
        .checked_mul(2)?
        .checked_add(q_degree)?
        .checked_add(1)?;
    let mut next_probe = q_degree.checked_add(3)?;
    let probe = |residue: &[Elem], modulus: &[Elem], budget: &mut usize| {
        let (n, d) = reconstruct(residue, modulus, q_degree, budget)?;
        let y = Elem::ratio(level, n, poly::mul(q, &d))?;
        (!y.exceeds_size_limit() && y.deriv(tower).add(&a.mul(&y)).sub(b).is_zero()).then_some(y)
    };
    while poly::degree(&modulus)? < limit {
        crate::cancellation::checkpoint().ok()?;
        digit_base = regular_part(digit_base, &weight, budget)?;
        if poly::degree(&digit_base)? == 0 {
            // Previous digits are valid even if no component can lift.
            return probe(&residue, &modulus, budget);
        }
        let inverse = poly::inverse_mod(&weight, &digit_base)?;
        let rem = poly::divrem(&target, &digit_base)?.1;
        let digit = poly::divrem(&poly::mul(&inverse, &rem), &digit_base)?.1;
        let applied = poly::add(
            &poly::mul(operator, &poly::derivative_x(&digit, level, tower)),
            &poly::mul(&weight, &digit),
        );
        target = poly::exact_div(&poly::sub(&target, &applied), &digit_base)?;
        residue = poly::add(&residue, &poly::mul(&modulus, &digit));
        if target.iter().chain(&residue).any(Coeff::exceeds_size_limit) {
            return None;
        }
        if target.is_empty() {
            // The caller replays the original differential equation.
            return Elem::ratio(level, residue, q.to_vec());
        }
        modulus = poly::mul(&modulus, &digit_base);
        let degree = poly::degree(&modulus)?;
        if degree >= next_probe || degree >= limit {
            if let Some(y) = probe(&residue, &modulus, budget) {
                return Some(y);
            }
            // Geometric probing avoids a full Euclidean pass per digit.
            next_probe = degree.checked_add(degree.checked_sub(q_degree)?)?;
        }
        let quotient = poly::exact_div(operator, &digit_base)?;
        let dv = poly::derivative_x(&digit_base, level, tower);
        weight = poly::add(&weight, &poly::mul(&quotient, &dv));
        if weight.iter().chain(&modulus).any(Coeff::exceeds_size_limit) {
            return None;
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::super::Kind;
    use super::*;

    fn mixed(kind: Kind) -> (Tower, Elem) {
        let mut tower = Tower::with_variable();
        let dx = Elem::gen_at(1).inv().unwrap();
        tower.push(Kind::Log, Elem::zero_at(1), dx.clone());
        let rate = Elem::gen_at(2).mul(&dx);
        if kind == Kind::Exp {
            tower.push(kind, rate.clone(), Elem::zero_at(2));
        } else {
            tower.push(kind, Elem::zero_at(2), rate.clone());
        }
        (tower, rate)
    }

    #[test]
    fn reconstruction_charges_nested_coefficients_before_division() {
        let t = Elem::gen_at(1);
        let residue = vec![t.clone(), Elem::zero(), t];
        let modulus = vec![Elem::one(), Elem::zero(), Elem::zero(), Elem::one()];
        // Reading the two inputs fits. Scaling the nested pivot across
        // both quotient positions does not.
        let mut budget = 32;
        assert!(reconstruct(&residue, &modulus, 0, &mut budget).is_none());
        assert_eq!(budget, 0);
        let mut budget = super::super::MAX_STEPS;
        let (num, den) = reconstruct(&residue, &modulus, 0, &mut budget).unwrap();
        let difference = poly::sub(&num, &poly::mul(&residue, &den));
        assert!(poly::divrem(&difference, &modulus).unwrap().1.is_empty());
    }

    #[test]
    fn reconstructs_a_hidden_exponential_pole() {
        let (tower, rate) = mixed(Kind::Exp);
        let t = Elem::gen_at(3);
        let b = t.add(&Elem::one()).pow_i(-2).unwrap();
        let a = rate.add(&t.mul(&b));
        // q=(1+t)^2, whereas the primitive coefficient 1/t has
        // a pole outside q at the exponential special place.
        let mut budget = super::super::MAX_STEPS;
        let y = solve(&a, &b, 3, &tower, &mut budget).unwrap();
        assert!(t.mul(&y).is_one());
        assert!(y.deriv(&tower).add(&a.mul(&y)).sub(&b).is_zero());
    }

    #[test]
    fn reconstructs_both_tangent_special_places_in_the_real_field() {
        let (tower, rate) = mixed(Kind::Tangent);
        let t = Elem::gen_at(3);
        let special = t.mul(&t).add(&Elem::one());
        let b = t.pow_i(-2).unwrap();
        let a = rate.mul(&t.add(&t)).add(&special.mul(&b));
        let y = super::super::solve(&a, &b, 3, &tower).unwrap();
        assert!(special.mul(&y).is_one());
        assert!(y.deriv(&tower).add(&a.mul(&y)).sub(&b).is_zero());
    }

    #[test]
    fn recovers_a_proper_primitive_before_the_constant_resonance() {
        let (tower, _) = mixed(Kind::Tangent);
        let t = Elem::gen_at(3);
        let b = t.inv().unwrap().deriv(&tower);
        let y = super::super::solve(&Elem::zero(), &b, 3, &tower).unwrap();
        assert!(y.deriv(&tower).sub(&b).is_zero());
    }

    #[test]
    fn repeated_resonant_factors_are_removed_completely() {
        // V=t^3(t+1), B=t. One gcd removal would leave t^2.
        let t = vec![Elem::zero(), Elem::one()];
        let shifted = vec![Elem::one(), Elem::one()];
        let v = poly::mul(&poly::mul(&poly::mul(&t, &t), &t), &shifted);
        let mut budget = super::super::MAX_STEPS;
        let regular = regular_part(v, &t, &mut budget).unwrap();
        assert_eq!(regular, shifted);
    }
}
