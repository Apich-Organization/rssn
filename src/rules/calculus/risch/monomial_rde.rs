//! Complete rational Risch equations on a certified single monomial
//! extension of Q(x). Finite normal, special and infinite valuations
//! bound the generator denominator and numerator degree. The remaining
//! coefficient equations over Q(x) can be coupled and overdetermined.
//! An invertible triangular derivative block gives the rational ODE
//! system. All remaining identities are retained as algebraic constraints.

use super::Q;
use super::elem::Coeff;
use super::elem::Elem;
use super::linear_rde::Constraint;
use super::linear_rde::{
    self,
};
use super::poly;
use super::primitive_rational;
use super::rational_rde;
use super::tower::Kind;
use super::tower::Tower;
use super::tower_rde;
use crate::rules::calculus::algebraic_field::Frac;
use num_traits::Signed;
use num_traits::ToPrimitive;

const MAX_WORK: usize = 1024;
const MAX_DEGREE: usize = 192;

type Polynomial = Vec<Frac>;

pub(super) enum Monomial {
    Primitive(Frac),
    Exponential(Frac),
    Tangent(Frac),
}

/// The trace or norm tests exclude algebraic realizations of the
/// generator over C(x). The exact rational tests are invariant under
/// extending constants from Q to C.
pub(super) fn certified(tower: &Tower) -> Option<Monomial> {
    let (a, b) = tower.monomial(2);
    let zero = Frac::zero();
    match tower.kind(2) {
        | Kind::Primitive | Kind::Log if a.is_zero() => {
            let rate = tower_rde::as_fraction(&b)?;
            if rational_rde::solve(&zero, &rate, MAX_DEGREE)
                .ok()?
                .is_none()
            {
                Some(Monomial::Primitive(rate))
            } else {
                None
            }
        },
        | Kind::Exp if b.is_zero() => {
            let rate = tower_rde::as_fraction(&a)?;
            let resonance = rational_rde::logarithmic_resonance(&zero, &rate, MAX_DEGREE).ok()?;
            (resonance == Some(0)).then_some(Monomial::Exponential(rate))
        },
        | Kind::Tangent if a.is_zero() => {
            let rate = tower_rde::as_fraction(&b)?;
            // The Cayley variable z=(1+it)/(1-it) obeys Dz/z=2i*rate.
            // Rational scaling preserves the norm obstruction.
            rational_rde::phase_is_transcendental(&rate, MAX_DEGREE)
                .ok()?
                .then_some(Monomial::Tangent(rate))
        },
        | _ => None,
    }
}

/// Returns the rational solution when it exists. An inner None is a
/// proved inconsistency. Uncertified fields and limits return outer None.
pub(super) fn solve(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
) -> super::CheckedSearch<Elem> {
    if level != 2 {
        return None;
    }
    let monomial = certified(tower)?;
    solve_certified(a, b, &monomial, tower)
}

pub(super) fn solve_certified(
    a: &Elem,
    b: &Elem,
    monomial: &Monomial,
    tower: &Tower,
) -> super::CheckedSearch<Elem> {
    if b.is_zero() {
        return Some(Some(Elem::zero_at(2)));
    }
    let a = a.embed(2);
    let b = b.embed(2);
    let mut fuel = MAX_WORK;
    let special = special_factor(monomial);
    let normal = tower_rde::normal_denominator(&a, &b, 2, tower, &mut fuel, &special)?;
    let mut denominator = Elem::ratio(2, normal, vec![Elem::one()])?;
    let degree_at_infinity = match monomial {
        | Monomial::Primitive(_) => None,
        | Monomial::Exponential(rate) => {
            let origin = edge_bound(&a, &b, &rate.neg(), false)?.max(0);
            let infinity = edge_bound(&a, &b, rate, true)?;
            denominator = with_special_power(&denominator, special, origin)?;
            Some(infinity)
        },
        | Monomial::Tangent(rate) => {
            let pole = tangent_special_bound(&a, &b, rate, &special)?;
            let infinity = tangent_infinity_bound(&a, &b, rate)?;
            denominator = with_special_power(&denominator, special, pole)?;
            Some(infinity)
        },
    };
    let numerator_bound = if let Some(infinity) = degree_at_infinity {
        let degree = poly::degree(denominator.polynomial_parts()?)?;
        let degree = i64::try_from(degree).ok()?.checked_add(infinity)?;
        if degree < 0 {
            return Some(None);
        }
        Some(usize::try_from(degree).ok()?)
    } else {
        None
    };
    // Substitute y=P/q and clear the denominators of the resulting
    // operator A*D(P)+B*P=C in the generator.
    let inverse = denominator.inv()?;
    let slope = a.sub(&denominator.deriv(tower).mul(&inverse)).embed(2);
    let rhs = b.mul(&denominator).embed(2);
    let (derivative_factor, multiplier, target, _) =
        clear_equation(&slope, &rhs, &Elem::zero_at(2))?;
    if matches!(monomial, Monomial::Primitive(_))
        && multiplier.len() > derivative_factor.len()
        && target.len() < multiplier.len()
    {
        return Some(None);
    }
    let degree = match monomial {
        | Monomial::Primitive(rate) => {
            primitive_rational::horizontal_degree(
                &derivative_factor,
                &multiplier,
                &target,
                rate,
                MAX_DEGREE,
            )?
        },
        | Monomial::Exponential(_) | Monomial::Tangent(_) => numerator_bound?,
    };
    if degree >= linear_rde::MAX_DIMENSION {
        return None;
    }
    let speed = generator_speed(monomial);
    let Some(answer) = solve_polynomial(&derivative_factor, &multiplier, &target, &speed, degree)?
    else {
        return Some(None);
    };
    let answer = answer
        .into_iter()
        .map(tower_rde::from_fraction)
        .collect::<Option<Vec<_>>>()?;
    let answer = Elem::ratio(2, answer, vec![Elem::one()])?.mul(&inverse);
    let identity = answer.deriv(tower).add(&a.mul(&answer));
    identity.sub(&b).is_zero().then_some(Some(answer))
}

fn special_factor(monomial: &Monomial) -> Vec<Elem> {
    match monomial {
        | Monomial::Primitive(_) => Vec::new(),
        | Monomial::Exponential(_) => vec![Elem::zero(), Elem::one()],
        | Monomial::Tangent(_) => vec![Elem::one(), Elem::zero(), Elem::one()],
    }
}

fn generator_speed(monomial: &Monomial) -> Polynomial {
    match monomial {
        | Monomial::Primitive(rate) => vec![rate.clone()],
        | Monomial::Exponential(rate) => vec![Frac::zero(), rate.clone()],
        | Monomial::Tangent(rate) => vec![rate.clone(), Frac::zero(), rate.clone()],
    }
}

fn with_special_power(
    denominator: &Elem,
    special: Vec<Elem>,
    order: i64,
) -> Option<Elem> {
    let degree = poly::degree(denominator.polynomial_parts()?)?
        .checked_add(poly::degree(&special)?.checked_mul(usize::try_from(order).ok()?)?)?;
    if degree > MAX_DEGREE {
        return None;
    }
    let factor = Elem::ratio(2, special, vec![Elem::one()])?.pow_i(order)?;
    Some(denominator.mul(&factor))
}

/// At t=i, D(t-i)/(t-i) has value 2i*rate. If a has a pole,
/// multiplication dominates differentiation. For regular a and y with
/// a pole of order m > pole(b) the leading u satisfies
/// Du/u=2im*rate-a(i). The Gaussian rational residue bound checks
/// the possible homogeneous resonance over the base field.
/// Real coefficients give the same bound at the conjugate t=-i.
fn tangent_special_bound(
    a: &Elem,
    b: &Elem,
    rate: &Frac,
    special: &[Elem],
) -> Option<i64> {
    let (_, a_den) = a.parts()?;
    let (_, b_den) = b.parts()?;
    let a_pole = multiplicity(a_den, special)?;
    let b_pole = multiplicity(b_den, special)?;
    if a_pole != 0 {
        return Some(b_pole.saturating_sub(a_pole).max(0));
    }
    let (a_num, _) = a.parts()?;
    let inverse = poly::inverse_mod(a_den, special)?;
    let residue = poly::divrem(&poly::mul(a_num, &inverse), special)?.1;
    let component = |index| {
        match residue.get(index) {
            | Some(coefficient) => tower_rde::as_fraction(coefficient),
            | None => Some(Frac::zero()),
        }
    };
    let slope = rate.scale_poly(&[Q::from_integer((-2).into())])?;
    let resonance =
        rational_rde::phase_pole_resonance(&component(0)?, &component(1)?, &slope, MAX_DEGREE)
            .ok()?;
    Some(b_pole.max(i64::from(resonance)))
}

fn multiplicity(
    denominator: &[Elem],
    factor: &[Elem],
) -> Option<i64> {
    let mut quotient = denominator.to_vec();
    for order in 0..=MAX_DEGREE {
        let (next, remainder) = poly::divrem(&quotient, factor)?;
        if !remainder.is_empty() {
            return i64::try_from(order).ok();
        }
        quotient = next;
    }
    None
}

/// D raises the leading degree of positive powers of t by one.
/// Only a linear leading multiplier can cancel this term. Nonpositive
/// degree solutions are always allowed by this bound.
fn tangent_infinity_bound(
    a: &Elem,
    b: &Elem,
    rate: &Frac,
) -> Option<i64> {
    let (b_degree, _) = edge(b, true)??;
    match edge(a, true)? {
        | Some((degree, _)) if degree > 1 => Some(b_degree.checked_sub(degree)?.max(0)),
        | Some((1, leading)) => {
            let order = leading.neg().div(rate)?;
            let resonance = positive_integer(&order)?.unwrap_or(0);
            Some(resonance.max(b_degree.checked_sub(1)?).max(0))
        },
        | _ => Some(b_degree.checked_sub(1)?.max(0)),
    }
}

fn positive_integer(value: &Frac) -> super::CheckedSearch<i64> {
    match (value.num.as_slice(), value.den.as_slice()) {
        | ([n], [_]) if n.is_integer() && n.is_positive() => Some(Some(n.to_integer().to_i64()?)),
        | _ => Some(None),
    }
}

/// The derivative preserves orders at the two special places of an
/// exponential generator. A pole in a makes the multiplier dominate;
/// for regular a only the one homogeneous edge resonance can raise the
/// pole order above that of b. At the origin, the pole coordinate is 1/t.
fn edge_bound(
    a: &Elem,
    b: &Elem,
    rate: &Frac,
    infinity: bool,
) -> Option<i64> {
    let (b_degree, _) = edge(b, infinity)??;
    let leading = edge(a, infinity)?;
    if let Some((degree, _)) = &leading
        && *degree > 0
    {
        return b_degree.checked_sub(*degree);
    }
    let a_constant = match leading {
        | Some((0, value)) => value,
        | _ => Frac::zero(),
    };
    let resonance = rational_rde::logarithmic_resonance(&a_constant, rate, MAX_DEGREE).ok()?;
    Some(b_degree.max(resonance.unwrap_or(b_degree)))
}

fn edge(
    value: &Elem,
    infinity: bool,
) -> super::CheckedSearch<(i64, Frac)> {
    let (numerator, denominator) = value.parts()?;
    if numerator.is_empty() {
        return Some(None);
    }
    let index = |p: &[Elem]| {
        if infinity {
            poly::degree(p)
        } else {
            p.iter().position(|coefficient| !coefficient.is_zero())
        }
    };
    let n = index(numerator)?;
    let d = index(denominator)?;
    let degree = i64::try_from(n).ok()?.checked_sub(i64::try_from(d).ok()?)?;
    let leading = tower_rde::as_fraction(numerator.get(n)?)?
        .div(&tower_rde::as_fraction(denominator.get(d)?)?)?;
    Some(Some((if infinity { degree } else { -degree }, leading)))
}

/// Exact limited integration in the lower monomial field:
/// D(y) = b + c*rate, with c a rational constant. A universal
/// denominator valid for every c comes from the union of the poles
/// of the two targets; any cancellation can only improve the bounds.
pub(super) fn limited(
    b: &Elem,
    rate: &Elem,
    monomial: &Monomial,
    tower: &Tower,
) -> super::CheckedSearch<(Elem, Q)> {
    if b.is_zero() {
        return Some(Some((Elem::zero_at(2), Q::zero())));
    }
    let b = b.embed(2);
    let rate = rate.embed(2);
    let special = special_factor(monomial);
    let zero = Elem::zero_at(2);
    let mut fuel = MAX_WORK;
    let bound =
        |v, fuel: &mut usize| tower_rde::normal_denominator(&zero, v, 2, tower, fuel, &special);
    let b_den = bound(&b, &mut fuel)?;
    let rate_den = bound(&rate, &mut fuel)?;
    let common = poly::checked_gcd(&b_den, &rate_den)?;
    let normal = poly::mul(&poly::exact_div(&b_den, &common)?, &rate_den);
    let mut q = Elem::ratio(2, normal, vec![Elem::one()])?;
    if !special.is_empty() {
        let pole =
            multiplicity(b.parts()?.1, &special)?.max(multiplicity(rate.parts()?.1, &special)?);
        q = with_special_power(&q, special, pole)?;
    }
    let b_degree = edge(&b, true)??.0.max(edge(&rate, true)??.0);
    let extra = match monomial {
        // At degree exceeding b by two the leading coefficient of y
        // is constant. The following equation would make the primitive
        // generator's rate exact in Q(x).
        | Monomial::Primitive(_) => b_degree.checked_add(1)?,
        // A homogeneous positive leading power here contradicts the
        // certified transcendence of the exponential generator.
        | Monomial::Exponential(_) => b_degree,
        | Monomial::Tangent(_) => b_degree.checked_sub(1)?,
    };
    let degree =
        poly::degree(q.polynomial_parts()?)?.checked_add(usize::try_from(extra.max(0)).ok()?)?;
    if degree.checked_add(2)? > linear_rde::MAX_DIMENSION {
        return None;
    }
    let inverse = q.inv()?;
    let slope = q.deriv(tower).mul(&inverse).neg().embed(2);
    let bq = b.mul(&q).embed(2);
    let rateq = rate.mul(&q).embed(2);
    let (a, m, rhs, parameter) = clear_equation(&slope, &bq, &rateq)?;
    let speed = generator_speed(monomial);
    let Some(mut answer) = solve_parametric_polynomial(&a, &m, &rhs, &parameter, &speed, degree)?
    else {
        return Some(None);
    };
    let c = answer.pop()?;
    let c = match (c.num.as_slice(), c.den.as_slice()) {
        | ([], [_]) => Q::zero(),
        | ([c], [_]) => c.clone(),
        | _ => return None,
    };
    let numerator = answer
        .into_iter()
        .map(tower_rde::from_fraction)
        .collect::<Option<Vec<_>>>()?;
    let y = Elem::ratio(2, numerator, vec![Elem::one()])?.mul(&inverse);
    let check = y.deriv(tower).sub(&b).sub(&Elem::from_q(&c).mul(&rate));
    check.is_zero().then_some(Some((y, c)))
}

fn clear_equation(
    slope: &Elem,
    rhs: &Elem,
    parameter: &Elem,
) -> Option<(Polynomial, Polynomial, Polynomial, Polynomial)> {
    let (slope_num, slope_den) = slope.parts()?;
    let (rhs_num, rhs_den) = rhs.parts()?;
    let (param_num, param_den) = parameter.parts()?;
    let lcm = |a: &[Elem], b: &[Elem]| {
        Some(poly::mul(
            &poly::exact_div(a, &poly::checked_gcd(a, b)?)?,
            b,
        ))
    };
    let common = lcm(&lcm(slope_den, rhs_den)?, param_den)?;
    let multiply = |num, den| {
        poly::mul(num, &poly::exact_div(&common, den)?)
            .iter()
            .map(tower_rde::as_fraction)
            .collect::<Option<Polynomial>>()
    };
    Some((
        common
            .iter()
            .map(tower_rde::as_fraction)
            .collect::<Option<Polynomial>>()?,
        multiply(slope_num, slope_den)?,
        multiply(rhs_num, rhs_den)?,
        multiply(param_num, param_den)?,
    ))
}

/// Multiplication by A has an invertible submatrix in the coefficient
/// rows beginning at its lowest degree. Solve that triangular block for
/// all x derivatives, then use the other rows as simultaneous constraints.
fn solve_polynomial(
    a: &[Frac],
    b: &[Frac],
    c: &[Frac],
    speed: &[Frac],
    degree: usize,
) -> super::CheckedSearch<Polynomial> {
    solve_parametric_polynomial(a, b, c, &[], speed, degree)
}

fn solve_parametric_polynomial(
    a: &[Frac],
    b: &[Frac],
    c: &[Frac],
    parameter: &[Frac],
    speed: &[Frac],
    degree: usize,
) -> super::CheckedSearch<Polynomial> {
    let count = degree.checked_add(1)?;
    let uses_parameter = !parameter.is_empty();
    let dimension = count.checked_add(usize::from(uses_parameter))?;
    let start = a.iter().position(|coefficient| !coefficient.is_zero())?;
    let stop = start.checked_add(count)?;
    let value = |p: &[Frac], index, shift| coefficient_at(p, index, shift);
    let mut generator_derivative =
        vec![Frac::zero(); a.len().checked_add(speed.len())?.checked_sub(1)?];
    for (i, coefficient) in a.iter().enumerate() {
        for (j, velocity) in speed.iter().enumerate() {
            generator_derivative[i + j] =
                bounded(generator_derivative[i + j].add(&bounded(coefficient.mul(velocity))?))?;
        }
    }
    let rows = c
        .len()
        .max(parameter.len())
        .max(b.len().checked_add(degree)?)
        .max(a.len().checked_add(degree)?)
        .max(
            generator_derivative
                .len()
                .checked_add(degree)?
                .saturating_sub(1),
        );
    let weights = |row| {
        let mut values = (0..count)
            .map(|column| algebraic_weight(b, &generator_derivative, row, column))
            .collect::<Option<Polynomial>>()?;
        if uses_parameter {
            values.push(value(parameter, row, 0).neg());
        }
        Some(values)
    };
    let mut constants = Vec::with_capacity(dimension);
    let mut differential: Vec<Polynomial> = Vec::with_capacity(dimension);
    for row in start..stop {
        crate::cancellation::checkpoint().ok()?;
        let mut rhs = value(c, row, 0);
        let mut coefficients = weights(row)?.iter().map(Frac::neg).collect::<Polynomial>();
        for (column, (previous, previous_rhs)) in differential.iter().zip(&constants).enumerate() {
            let weight = value(a, row, column);
            rhs = bounded(rhs.sub(&bounded(weight.mul(previous_rhs))?))?;
            for (coefficient, previous) in coefficients.iter_mut().zip(previous) {
                *coefficient = bounded(coefficient.sub(&bounded(weight.mul(previous))?))?;
            }
        }
        constants.push(bounded(rhs.div(&a[start]))?);
        let divided = coefficients
            .iter()
            .map(|coefficient| bounded(coefficient.div(&a[start])))
            .collect::<Option<Polynomial>>()?;
        differential.push(divided);
    }
    let mut constraints = Vec::new();
    for row in (0..start).chain(stop..rows) {
        crate::cancellation::checkpoint().ok()?;
        let mut rhs = value(c, row, 0);
        let mut coefficients = weights(row)?;
        for (column, (previous, previous_rhs)) in differential.iter().zip(&constants).enumerate() {
            let weight = value(a, row, column);
            rhs = bounded(rhs.sub(&bounded(weight.mul(previous_rhs))?))?;
            for (coefficient, previous) in coefficients.iter_mut().zip(previous) {
                *coefficient = bounded(coefficient.add(&bounded(weight.mul(previous))?))?;
            }
        }
        if coefficients.iter().all(Frac::is_zero) {
            if !rhs.is_zero() {
                return Some(None);
            }
        } else {
            constraints.push(Constraint {
                coefficients,
                value: rhs,
            });
        }
    }
    if uses_parameter {
        // c is a constant. Keep this equation separate from the
        // derivatives of the polynomial coefficients.
        differential.push(vec![Frac::zero(); dimension]);
        constants.push(Frac::zero());
    }
    linear_rde::solve_constrained(&differential, &constants, &constraints).ok()
}

fn coefficient_at(
    p: &[Frac],
    row: usize,
    shift: usize,
) -> Frac {
    row.checked_sub(shift)
        .and_then(|index| p.get(index))
        .cloned()
        .unwrap_or_else(Frac::zero)
}

fn algebraic_weight(
    b: &[Frac],
    generator_derivative: &[Frac],
    row: usize,
    column: usize,
) -> Option<Frac> {
    let coefficient = coefficient_at(b, row, column);
    if column == 0 {
        return Some(coefficient);
    }
    let speed = coefficient_at(generator_derivative, row, column - 1);
    let speed = bounded(speed.scale_poly(&[Q::from_integer(column.into())]))?;
    bounded(coefficient.add(&speed))
}

fn bounded(value: Option<Frac>) -> Option<Frac> {
    let value = value?;
    (value.num.len().max(value.den.len()).saturating_sub(1) <= MAX_DEGREE).then_some(value)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn integer(value: i64) -> Elem {
        Elem::from_q(&Q::from_integer(value.into()))
    }

    #[test]
    fn exponential_rde_bounds_normal_poles_and_both_laurent_resonances() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one_at(1), Elem::zero());
        let x = Elem::gen_at(1);
        let t = Elem::gen_at(2);
        let inverse = t.add(&x).inv().unwrap();
        let fixtures = [
            // A pole of order three in y, with order two in b. The
            // homogeneous equation at the origin permits that pole.
            (integer(3).add(&t.mul(&inverse)), t.pow_i(-3).unwrap()),
            // The top degree of y exceeds that of b at the other end.
            (integer(-4).add(&inverse), t.pow_i(4).unwrap()),
            // Simultaneous normal poles and a multiplier pole at origin.
            (
                inverse.add(&t.inv().unwrap()).sub(&t.pow_i(2).unwrap()),
                x.mul(&inverse.pow_i(2).unwrap()).mul(&t.pow_i(-2).unwrap()),
            ),
        ];
        for (a, y) in fixtures {
            let b = y.deriv(&tower).add(&a.mul(&y));
            let solution = solve(&a, &b, 2, &tower).unwrap().unwrap();
            assert!(
                solution
                    .deriv(&tower)
                    .add(&a.mul(&solution))
                    .sub(&b)
                    .is_zero()
            );
        }
        let a = t.add(&Elem::one()).neg().mul(&inverse.pow_i(2).unwrap());
        assert_eq!(solve(&a, &inverse, 2, &tower), Some(None));
    }

    #[test]
    fn a_primitive_rate_with_a_multiple_vertical_pole_uses_residue_resonance() {
        let mut tower = Tower::with_variable();
        let x = Elem::gen_at(1);
        let inv = x.inv().unwrap();
        let rate = inv.add(&inv.pow_i(2).unwrap());
        tower.push(Kind::Primitive, Elem::zero(), rate.clone());
        let t = Elem::gen_at(2);
        let a = integer(-4).mul(&rate).mul(&t.add(&x).inv().unwrap());
        let y = t.pow_i(4).unwrap();
        let b = y.deriv(&tower).add(&a.mul(&y));
        let answer = solve(&a, &b, 2, &tower).unwrap().unwrap();
        assert!(answer.deriv(&tower).add(&a.mul(&answer)).sub(&b).is_zero());
    }

    #[test]
    fn tangent_rde_combines_special_and_normal_denominators() {
        let mut tower = Tower::with_variable();
        let x = Elem::gen_at(1);
        let rate = x.pow_i(-2).unwrap().neg();
        tower.push(Kind::Tangent, Elem::zero(), rate.clone());
        let t = Elem::gen_at(2);
        let special = t.pow_i(2).unwrap().add(&Elem::one());
        let normal = t.add(&x);
        let fixtures = [
            // D cancels the top ordinary order at the two conjugate
            // places. The imaginary part of a(±i) recovers order three
            // even though the RHS has only order two there.
            (
                integer(6)
                    .mul(&rate)
                    .mul(&t)
                    .add(&special.mul(&normal.inv().unwrap())),
                special.pow_i(-3).unwrap(),
            ),
            // At infinity, the multiplier cancels the degree-five
            // derivative term. A polynomial of degree four is needed.
            (integer(-4).mul(&rate).mul(&t), t.pow_i(4).unwrap()),
            // An actual multiplier pole at the special places forces
            // the unknown's pole order from that of the right-hand side.
            (
                special.inv().unwrap().add(&normal.inv().unwrap()),
                special.pow_i(-1).unwrap().mul(&normal.pow_i(-2).unwrap()),
            ),
        ];
        for (a, y) in fixtures {
            let b = y.deriv(&tower).add(&a.mul(&y));
            let solution = solve(&a, &b, 2, &tower).unwrap().unwrap();
            assert!(
                solution
                    .deriv(&tower)
                    .add(&a.mul(&solution))
                    .sub(&b)
                    .is_zero()
            );
        }
        let b = normal.inv().unwrap();
        assert_eq!(solve(&Elem::zero(), &b, 2, &tower), Some(None));
    }

    #[test]
    fn rectangular_rows_constrain_the_homogeneous_freedom() {
        let zero = Frac::zero();
        let one = Frac::constant(Q::one());
        // P' + t P = t, with t constant in this test of the coefficient
        // solve. The t² equation selects P=1 from the differential
        // system's affine space of solutions.
        let answer = solve_polynomial(
            std::slice::from_ref(&one),
            &[zero.clone(), one.clone()],
            &[zero.clone(), one.clone()],
            std::slice::from_ref(&zero),
            1,
        )
        .unwrap()
        .unwrap();
        assert_eq!(answer, vec![one, zero]);
    }
}
