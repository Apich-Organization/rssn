//! Integration in a real tangent extension, Bronstein ISSAC'98 §3.7.
//!
//! The distinguished factor of `t'=rate*(1+t^2)` is `p=1+t^2`.
//! Normal denominators undergo the ordinary Hermite and residue reductions.
//! At `p`, reducing `V/p^m` gives the coupled Risch equations over the
//! coefficient field obtained from `D(V)-2*m*rate*t*V` modulo `p`.

use super::Q;
use super::alg;
use super::alg::Integral;
use super::certified::Obstruction;
use super::elem::Coeff;
use super::elem::Elem;
use super::monomial_rde;
use super::monomial_rde::Monomial;
use super::poly;
use super::rational_rde;
use super::tower::Tower;
use super::tower_rde;

const MAX_FACTORS: usize = 96;

pub(super) fn integrate(
    f: &Elem,
    level: usize,
    tower: &Tower,
) -> Option<Integral> {
    decide(f, level, tower, false)?.ok()
}

/// Certifying tangent integration requires that the Cayley generator
/// be transcendental over C(x). The resulting pole and infinity
/// obstructions are consequences of Liouville reduction in C(x,t).
pub(super) fn analyze(
    f: &Elem,
    level: usize,
    tower: &Tower,
) -> Option<Result<Integral, Obstruction>> {
    if level != 2 || !matches!(monomial_rde::certified(tower), Some(Monomial::Tangent(_))) {
        return None;
    }
    decide(&f.embed(level), level, tower, true)
}

fn decide(
    f: &Elem,
    level: usize,
    tower: &Tower,
    certified: bool,
) -> Option<Result<Integral, Obstruction>> {
    let (_, rate) = tower.monomial(level);
    let p = vec![Elem::one(), Elem::zero(), Elem::one()];
    let (num, den) = f.parts()?;
    if poly::degree(den)? > MAX_FACTORS {
        return None;
    }
    let (whole, proper) = poly::divrem(num, den)?;
    let (mut h, mut powers) = (den.to_vec(), vec![vec![Elem::one()]]);
    while let Some(quotient) = poly::exact_div(&h, &p) {
        h = quotient;
        powers.push(poly::mul(powers.last()?, &p));
    }
    let special_den = powers.last()?;
    let special_num = if powers.len() > 1 {
        let inverse = poly::inverse_mod(&h, special_den)?;
        poly::divrem(&poly::mul(&proper, &inverse), special_den)?.1
    } else {
        Vec::new()
    };
    let normal_num = poly::exact_div(
        &poly::sub(&proper, &poly::mul(&special_num, &h)),
        special_den,
    )?;
    let (mut rational, remaining_num, remaining_den) = alg::hermite(&normal_num, &h, level, tower)?;
    let normal_residual = Elem::ratio(level, remaining_num, remaining_den)?;
    let (mut logs, normal_polynomial) = if certified {
        match super::certified::normal_logarithms(normal_residual, level, tower)? {
            | Ok(result) => result,
            | Err(reason) => return Some(Err(reason)),
        }
    } else {
        alg::log_part(&normal_residual, level, tower)?
    };

    let mut special = Elem::ratio(level, special_num, special_den.clone())?;
    for (order, power) in powers.iter().enumerate().skip(1).rev() {
        crate::cancellation::checkpoint().ok()?;
        if special.is_polynomial() {
            break;
        }
        let (num, den) = special.parts()?;
        let up = poly::mul(num, &poly::exact_div(power, den)?);
        let residue = poly::divrem(&up, &p)?.1;
        if residue.is_empty() {
            continue;
        }
        // In the residue algebra t maps to i. This phase is the imaginary
        // slope of the Risch equation for V mod p.
        let weight = Q::from_integer((-2 * i64::try_from(order).ok()?).into());
        let phase_elem = rate.mul(&Elem::from_q(&weight));
        let re_elem = residue.first()?;
        let im_elem = residue.get(1).cloned().unwrap_or_else(Elem::zero);
        let solved = if let (Some(phase), Some(re), Some(im)) = (
            tower_rde::as_fraction(&phase_elem),
            tower_rde::as_fraction(re_elem),
            tower_rde::as_fraction(&im_elem),
        ) {
            rational_rde::solve_rational_phase(
                &crate::rules::calculus::algebraic_field::Frac::zero(),
                &phase,
                &re,
                &im,
                MAX_FACTORS,
            )
            .ok()?
            .and_then(|(r, i)| Some((tower_rde::from_fraction(r)?, tower_rde::from_fraction(i)?)))
        } else {
            solve_coupled_tower(&phase_elem, re_elem, &im_elem, level - 1, tower)
        };
        let Some((re, im)) = solved else {
            // At a finite special place a logarithmic derivative is
            // regular. A rational primitive cannot have higher order
            // than the RHS unless its leading homogeneous solution
            // contradicts the transcendence of the Cayley generator.
            return certified.then_some(Err(Obstruction::RischEquation));
        };
        let numerator = vec![re, im];
        let term = Elem::ratio(level, numerator, power.clone())?;
        special = special.sub(&term.deriv(tower));
        rational = rational.add(&term);
    }
    let mut polynomial = poly::add(&whole, normal_polynomial.polynomial_parts()?);
    polynomial = poly::add(&polynomial, special.polynomial_parts()?);
    let rate_inverse = rate.inv();
    while polynomial.len() > 2 {
        let degree = poly::degree(&polynomial)?;
        let scale = Elem::from_q(&Q::from_integer((degree - 1).into()));
        let leading = polynomial
            .last()?
            .mul(rate_inverse.as_ref()?)
            .mul(&scale.inv()?);
        let mut term = vec![Elem::zero(); degree - 1];
        term.push(leading);
        let derivative = poly::derivative_x(&term, level, tower);
        polynomial = poly::sub(&polynomial, &derivative);
        if poly::degree(&polynomial).is_some_and(|remaining| remaining >= degree) {
            return None;
        }
        rational = rational.add(&Elem::ratio(level, term, vec![Elem::one()])?);
    }
    if let Some(linear) = polynomial.get(1) {
        let Some(coefficient) = linear.mul(rate_inverse.as_ref()?).as_q() else {
            // The only logarithmic contribution at horizontal infinity
            // comes from the two invariant linear factors after extending
            // constants to C. Its t coefficient is a constant times rate.
            return certified.then_some(Err(Obstruction::NonconstantResidue));
        };
        let residue = coefficient / Q::from_integer(2.into());
        logs.push(alg::LogTerm::Rational(
            residue,
            Elem::ratio(level, p, vec![Elem::one()])?,
        ));
    }
    if let Some(constant) = polynomial.first() {
        let answer = alg::integrate_level(&constant.embed(level - 1), level - 1, tower)?;
        rational = rational.add(&answer.rational);
        logs.extend(answer.logs);
    }
    Some(Ok(Integral { rational, logs }))
}

/// Coupled Real RDE `(D(u) - phase*v, D(v) + phase*u) = (re, im)` over a
/// general tower level when `Q(x)` `rational_rde` does not directly apply.
fn solve_coupled_tower(
    phase: &Elem,
    re: &Elem,
    im: &Elem,
    base_level: usize,
    tower: &Tower,
) -> Option<(Elem, Elem)> {
    if phase.is_zero() {
        let u = tower_rde::solve(&Elem::zero(), re, base_level, tower)?;
        let v = tower_rde::solve(&Elem::zero(), im, base_level, tower)?;
        return Some((u, v));
    }
    // Check constant-ratio / constant-solution ansatz u = c1, v = c2 when re, im are proportional to phase.
    if let (Some(c_u), Some(c_v)) = (
        im.mul(&phase.inv()?).as_q(),
        re.neg().mul(&phase.inv()?).as_q(),
    ) {
        let u = Elem::from_q(&c_u).embed(base_level);
        let v = Elem::from_q(&c_v).embed(base_level);
        if u.deriv(tower).sub(&phase.mul(&v)).sub(re).is_zero()
            && v.deriv(tower).add(&phase.mul(&u)).sub(im).is_zero()
        {
            return Some((u, v));
        }
    }
    None
}


#[cfg(test)]
mod tests {
    use super::super::tower::Kind;
    use super::*;

    #[test]
    fn transcendental_tangent_decides_special_and_infinite_obstructions() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Tangent, Elem::zero(), Elem::one_at(1));
        let x = Elem::gen_at(1);
        let t = Elem::gen_at(2);
        let p = t.pow_i(2).unwrap().add(&Elem::one());
        let special = p.mul(&x).inv().unwrap();
        assert!(matches!(
            analyze(&special, 2, &tower),
            Some(Err(Obstruction::RischEquation))
        ));
        assert!(matches!(
            analyze(&x.mul(&t), 2, &tower),
            Some(Err(Obstruction::NonconstantResidue))
        ));
        let solved = p.inv().unwrap();
        let primitive = analyze(&solved, 2, &tower).unwrap().unwrap();
        assert!(alg::verifies(&solved, &primitive, &tower));
    }
}
