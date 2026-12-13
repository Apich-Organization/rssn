//! An exponential over one certified primitive, exponential or tangent
//! monomial. The lower field's logarithmic derivatives have only simple
//! poles at normal places and no poles at finite special places. At
//! infinity they can grow linearly for a tangent, with leading term an
//! integer multiple of the tangent rate. A rate violating these
//! restrictions rules out the norm of an algebraic upper generator.
//!
//! Once admitted, the outer layer uses ordinary exact normal residue
//! reduction and Laurent separation. A nonzero mode has its multiplier
//! in the whole lower field. The single-monomial rational RDE solver
//! treats that multiplier's normal denominators and special resonances
//! before deciding the remaining coefficient system.

use super::Checked;
use super::Obstruction;
use super::Scheme;
use super::independent;
use super::is_rational_derivative;
use super::modes;
use super::normal_logarithms;
use super::spend;
use super::split_exponential;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::risch::Q;
use crate::rules::calculus::risch::alg::Integral;
use crate::rules::calculus::risch::alg::{
    self,
};
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::elem::Elem;
use crate::rules::calculus::risch::monomial_rde::Monomial;
use crate::rules::calculus::risch::monomial_rde::{
    self,
};
use crate::rules::calculus::risch::poly;
use crate::rules::calculus::risch::rational_rde;
use crate::rules::calculus::risch::tower::Kind;
use crate::rules::calculus::risch::tower::Tower;
use crate::rules::calculus::risch::tower_rde;

const MAX_BASE_DEGREE: usize = 192;

pub(super) fn integrate(
    f: &Elem,
    tower: &Tower,
    fuel: &mut usize,
) -> Checked<Integral> {
    if tower.depth() != 3 || tower.kind(3) != Kind::Exp {
        return None;
    }
    let lower = monomial_rde::certified(tower)?;
    let (rate, offset) = tower.monomial(3);
    if !offset.is_zero() || !certifies_upper(&rate, &lower)? {
        return None;
    }
    let (normal, principal) = split_exponential(&f.embed(3), 3)?;
    let (mut exact, remainder) = tower_rde::normal_reduce(&Elem::zero(), normal, 3, tower, fuel)?;
    let (mut logs, polynomial) = match normal_logarithms(remainder, 3, tower)? {
        | Ok(result) => result,
        | Err(reason) => return Some(Err(reason)),
    };
    let generator = Elem::gen_at(3);
    let mut unresolved = false;
    for (power, coefficient) in modes(principal, &polynomial)? {
        spend(fuel)?;
        if power == 0 {
            let answer = match Scheme::new(tower, 2) {
                | Some(lower) => lower.integrate(&coefficient, 2, fuel),
                | None => {
                    crate::rules::calculus::risch::tangent::analyze(&coefficient, 2, tower)
                        .or_else(|| alg::integrate_level(&coefficient.embed(2), 2, tower).map(Ok))
                },
            };
            match answer {
                | Some(Ok(primitive)) => {
                    exact = exact.add(&primitive.rational);
                    logs.extend(primitive.logs);
                },
                | Some(Err(reason)) => return Some(Err(reason)),
                | None => unresolved = true,
            }
        } else {
            let multiplier = rate.mul(&Elem::from_q(&Q::from_integer(power.into())));
            match monomial_rde::solve_certified(&multiplier, &coefficient, &lower, tower) {
                | Some(Some(primitive)) => {
                    exact = exact.add(&primitive.mul(&generator.pow_i(power)?));
                },
                | Some(None) => return Some(Err(Obstruction::RischEquation)),
                | None => unresolved = true,
            }
        }
    }
    (!unresolved).then_some(Ok(Integral {
        rational: exact,
        logs,
    }))
}

fn certifies_upper(
    rate: &Elem,
    lower: &Monomial,
) -> Option<bool> {
    let element = rate.embed(2);
    let (numerator, denominator) = element.parts()?;
    if numerator.is_empty() {
        return Some(false);
    }
    let tangent_rate = if let Monomial::Tangent(inner_rate) = lower {
        Some(inner_rate)
    } else {
        None
    };
    let growth = poly::degree(numerator)?.saturating_sub(poly::degree(denominator)?);
    if growth > usize::from(tangent_rate.is_some()) {
        return Some(true);
    }
    if let Some(inner_rate) = tangent_rate {
        let special = [Elem::one(), Elem::zero(), Elem::one()];
        if poly::degree(&poly::checked_gcd(denominator, &special)?)? > 0 {
            return Some(true);
        }
        if growth == 1 {
            let leading = tower_rde::as_fraction(numerator.last()?)?;
            let divisor = tower_rde::as_fraction(denominator.last()?)?.mul(inner_rate)?;
            let candidate = leading.div(&divisor)?;
            if candidate.num.len() > 1 || candidate.den.len() > 1 {
                return Some(true);
            }
        }
    }
    if matches!(lower, Monomial::Exponential(_)) && denominator.first().is_some_and(Coeff::is_zero)
    {
        // The fraction is reduced, so a zero denominator constant term
        // means an actual pole at the special origin.
        return Some(true);
    }
    let repeated = poly::checked_gcd(denominator, &poly::formal_derivative(denominator))?;
    if poly::degree(&repeated)? > 0 {
        return Some(true);
    }
    let rate = tower_rde::as_fraction(rate)?;
    match lower {
        | Monomial::Primitive(_) => {
            // A rational logarithmic derivative in a primitive layer can
            // have no factors depending on the generator: each such
            // factor would give a normal pole.
            let resonance =
                rational_rde::logarithmic_resonance(&Frac::zero(), &rate, MAX_BASE_DEGREE).ok()?;
            Some(resonance == Some(0))
        },
        | Monomial::Exponential(inner_rate) => {
            // A rational log derivative in the lower field is Dlog R +
            // m*inner_rate, where R is rational in x. For two independent
            // exact rational differentials this equality is impossible.
            if is_rational_derivative(inner_rate)? && is_rational_derivative(&rate)? {
                independent(&[inner_rate.clone(), rate])
            } else {
                None
            }
        },
        | Monomial::Tangent(_) => {
            // With no generator-dependent poles, the only possible
            // t-factors of a logarithm argument are t ± i. Their
            // exponents must sum to zero to cancel the linear term
            // at infinity. Their net contribution is purely imaginary.
            // The real part of Dlog R is Dlog(R*conj(R))/2, which
            // cannot have a polynomial part, a multiple pole, or a
            // nonrational residue.
            let resonance =
                rational_rde::logarithmic_resonance(&Frac::zero(), &rate, MAX_BASE_DEGREE).ok()?;
            Some(resonance == Some(0))
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn normal_double_poles_certify_a_nested_exponential() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one_at(1), Elem::zero());
        let x = Elem::gen_at(1);
        let t = Elem::gen_at(2);
        let phase = t.add(&x).inv().unwrap();
        tower.push(Kind::Exp, phase.deriv(&tower), Elem::zero());
        let product = phase.mul(&Elem::gen_at(3));
        let input = product.deriv(&tower);
        let positive = integrate(&input, &tower, &mut 1024).unwrap().unwrap();
        assert!(alg::verifies(&input, &positive, &tower));
        assert!(matches!(
            integrate(&product, &tower, &mut 1024),
            Some(Err(Obstruction::RischEquation))
        ));
    }

    #[test]
    fn exponential_over_a_tangent_uses_the_special_place_solver() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Tangent, Elem::zero(), Elem::one_at(1));
        let x = Elem::gen_at(1);
        let t = Elem::gen_at(2);
        let phase = t.add(&x).inv().unwrap();
        tower.push(Kind::Exp, phase.deriv(&tower), Elem::zero());
        let product = phase.mul(&Elem::gen_at(3));
        let input = product.deriv(&tower);
        let positive = integrate(&input, &tower, &mut 1024).unwrap().unwrap();
        assert!(alg::verifies(&input, &positive, &tower));
        assert!(matches!(
            integrate(&product, &tower, &mut 1024),
            Some(Err(Obstruction::RischEquation))
        ));
    }

    #[test]
    fn logarithmic_rates_of_a_tangent_do_not_certify_an_upper_exponential() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Tangent, Elem::zero(), Elem::one_at(1));
        let t = Elem::gen_at(2);
        let p = t.pow_i(2).unwrap().add(&Elem::one());
        let rate = p.deriv(&tower).mul(&p.inv().unwrap());
        let lower = monomial_rde::certified(&tower).unwrap();
        assert!(!certifies_upper(&rate, &lower).unwrap_or(false));
        // A genuine pole at an invariant place excludes a log derivative
        // although that place is not normal.
        assert_eq!(certifies_upper(&p.inv().unwrap(), &lower), Some(true));
    }

    #[test]
    fn an_exponential_of_a_logarithm_is_not_a_certified_monomial() {
        let mut tower = Tower::with_variable();
        let rate = Elem::gen_at(1).inv().unwrap();
        tower.push(Kind::Log, Elem::zero(), rate.clone());
        tower.push(Kind::Exp, rate, Elem::zero());
        let input = Elem::gen_at(3).add(&Elem::one()).inv().unwrap();
        assert!(integrate(&input, &tower, &mut 1024).is_none());
    }
}
