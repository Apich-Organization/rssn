//! Risch equations `D y + a*y = b` over the elementary monomial tower.
//!
//! Normal poles reduce to lower multiplicity by a modular solve in the
//! residue algebra when a is regular there. On a degree-preserving layer
//! a sufficiently high polynomial part of a fixes successive leading
//! coefficients directly. Constant-in-the-generator exponential modes
//! descend independently to the coefficient field. Primitive modes are
//! coupled by the derivative of their generator. A differential congruence
//! lift and rational reconstruction also handle mixed special poles without
//! needing the complete resonance lattice of the lower field.

mod exponential;
mod lift;

mod phase;

pub(super) use phase::solve_phase;

use std::collections::BTreeMap;

use num_traits::Signed;
use num_traits::ToPrimitive;

use super::Q;
use super::alg::rational_roots_of;
use super::alg::residue_polynomial;
use super::alg::split_principal;
use super::elem::Coeff;
use super::elem::Elem;
use super::poly;
use super::rational_rde;
use super::tower::Kind;
use super::tower::Tower;
use crate::rules::calculus::algebraic_field::Frac;

const MAX_DEGREE: usize = 192;
const MAX_STEPS: usize = 1024;

pub(super) fn solve(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
) -> Option<Elem> {
    let mut budget = MAX_STEPS;
    let answer = if let Some(answer) = solve_level(a, b, level, tower, &mut budget) {
        answer
    } else if let Some(decision) = super::certified::solve_rational_slope(a, b, level, tower) {
        decision.ok()?
    } else if let Some(decision) = super::monomial_rde::solve(a, b, level, tower) {
        decision?
    } else {
        lift::solve(a, b, level, tower, &mut budget)?
    };
    let derivative = answer.deriv(tower).add(&a.mul(&answer));
    derivative.sub(b).is_zero().then_some(answer)
}

fn solve_level(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<Elem> {
    spend(budget)?;
    if b.is_zero() {
        return Some(Elem::zero_at(level));
    }
    if level == 0 {
        return Some(b.mul(&a.inv()?));
    }
    if level == 1 {
        let found = rational_rde::solve(&as_fraction(a)?, &as_fraction(b)?, MAX_DEGREE).ok()??;
        return from_fraction(found);
    }
    if tower.kind(level) == Kind::Tangent {
        // This recurrence assumes a degree-preserving derivation.
        return None;
    }
    let a = a.embed(level);
    let b = b.embed(level);
    if tower.kind(level) == Kind::Exp
        && let Some(answer) = exponential_laurent(&a, &b, level, tower, budget)
    {
        return Some(answer);
    }
    // A special pole in b cannot be removed by ordinary normal-place
    // reduction. Non-polynomial slopes may couple both Laurent edges
    // through the normal factors even when b is a polynomial.
    if tower.kind(level) == Kind::Exp
        && (!a.is_polynomial() || (a.polynomial_parts()?.len() > 1 && !b.is_polynomial()))
        && let Some(answer) = exponential::rational(&a, &b, level, tower, budget)
    {
        return Some(answer);
    }
    let Some(slope) = a.polynomial_parts() else {
        return rational_normal(&a, &b, level, tower, budget);
    };
    let (a_t, b_t) = tower.monomial(level);
    let exponential = tower.kind(level) == Kind::Exp;

    let (special, normal) = if exponential && slope.len() <= 1 {
        split_principal(&b, level)?.unwrap_or_else(|| (Vec::new(), b.clone()))
    } else {
        (Vec::new(), b.clone())
    };
    let (mut answer, remaining) = normal_reduce(&a, normal, level, tower, budget)?;
    let polynomial = remaining.polynomial_parts()?;
    if slope.len() > 1 {
        let leading = slope.last()?.inv()?;
        let a_degree = poly::degree(slope)?;
        let mut target = remaining;
        // D cannot raise the degree on these monomial extensions. For
        // a polynomial multiplier of degree > 0, the current leading term
        // of a*y therefore determines the next coefficient of y uniquely.
        while !target.is_zero() {
            spend(budget)?;
            let terms = target.polynomial_parts()?;
            let degree = poly::degree(terms)?.checked_sub(a_degree)?;
            let coefficient = terms.last()?.mul(&leading);
            let monomial = in_level(level, degree, coefficient)?;
            answer = answer.add(&monomial);
            target = target.sub(&monomial.deriv(tower).add(&a.mul(&monomial)));
        }
    } else if exponential {
        let base = slope.first().cloned().unwrap_or_else(Elem::zero);
        let terms = polynomial
            .iter()
            .cloned()
            .enumerate()
            .map(|(degree, c)| Some((i64::try_from(degree).ok()?, c)))
            .chain(special.into_iter().map(Some));
        for term in terms {
            let (degree, coefficient) = term?;
            if coefficient.is_zero() {
                continue;
            }
            let multiplier = a_t.mul(&Elem::from_q(&Q::from_integer(degree.into())));
            let value = solve_level(
                &base.add(&multiplier),
                &coefficient,
                level - 1,
                tower,
                budget,
            )?;
            answer = answer.add(&value.mul(&Elem::gen_at(level).pow_i(degree)?));
        }
    } else {
        let multiplier = slope.first().cloned().unwrap_or_else(Elem::zero);
        if level == 2
            && let Some(part) = primitive_block(&multiplier, &b_t, polynomial)
        {
            return Some(answer.add(&part));
        }
        let mut higher = Elem::zero_at(level - 1);
        for (degree, coefficient) in polynomial.iter().enumerate().rev() {
            let weight = Elem::from_q(&Q::from_integer(degree.checked_add(1)?.into()));
            let rhs = coefficient.sub(&b_t.mul(&higher).mul(&weight));
            let value = solve_level(&multiplier, &rhs, level - 1, tower, budget)?;
            answer = answer.add(&in_level(level, degree, value.clone())?);
            higher = value;
        }
    }
    Some(answer)
}

/// A Laurent multiplier can force the lowest mode, the highest mode, or
/// both. On an unforced side, modes outside the RHS's support can occur
/// only at a homogeneous resonance. Logarithmic derivative constraints
/// bound this extra mode in the lower tower, including negative powers.
fn exponential_laurent(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<Elem> {
    let a = laurent(a)?;
    let mut b = laurent(b)?;
    let a_lo = *a.first_key_value()?.0;
    let a_hi = *a.last_key_value()?.0;
    let b_lo = *b.first_key_value()?.0;
    let b_hi = *b.last_key_value()?.0;
    if a_lo == 0 && a_hi == 0 {
        return None;
    }
    let (rate, _) = tower.monomial(level);
    let resonance = if a_lo >= 0 || a_hi <= 0 {
        let a_0 = a.get(&0).cloned().unwrap_or_else(Elem::zero);
        exponential::resonance(&a_0, &rate, level, tower, budget)?
    } else {
        None
    };
    let minimum = if a_lo < 0 {
        b_lo.checked_sub(a_lo)?
    } else {
        b_lo.min(resonance.unwrap_or(b_lo))
    };
    let maximum = if a_hi > 0 {
        b_hi.checked_sub(a_hi)?
    } else {
        b_hi.max(resonance.unwrap_or(b_hi))
    };
    if maximum.checked_sub(minimum)? > i64::try_from(MAX_DEGREE).ok()? {
        return None;
    }

    let edge = if a_hi > 0 { a_hi } else { a_lo };
    let inverse = a.get(&edge)?.inv()?;
    let mut answer = Elem::zero_at(level);
    let t = Elem::gen_at(level);
    while let Some((&degree, coefficient)) = if edge > 0 {
        b.last_key_value()
    } else {
        b.first_key_value()
    } {
        spend(budget)?;
        let index = degree.checked_sub(edge)?;
        if index < minimum || index > maximum || index.unsigned_abs() > MAX_DEGREE as u64 {
            return None;
        }
        let coefficient = coefficient.mul(&inverse);
        let factor = Elem::from_q(&Q::from_integer(index.into()));
        let derivative = coefficient
            .deriv(tower)
            .add(&factor.mul(&rate).mul(&coefficient));
        subtract_mode(&mut b, index, &derivative);
        for (&mode, multiplicand) in &a {
            subtract_mode(
                &mut b,
                index.checked_add(mode)?,
                &coefficient.mul(multiplicand),
            );
        }
        if b.contains_key(&degree) {
            return None;
        }
        answer = answer.add(&t.pow_i(index)?.mul(&coefficient));
    }
    Some(answer)
}

fn laurent(element: &Elem) -> Option<BTreeMap<i64, Elem>> {
    let (num, den) = element.parts()?;
    let offset = i64::try_from(poly::degree(den)?).ok()?;
    let (leading, lower) = den.split_last()?;
    if !poly::is_zero(lower) {
        return None;
    }
    let inverse = leading.inv()?;
    num.iter()
        .enumerate()
        .filter(|(_, c)| !c.is_zero())
        .map(|(degree, c)| {
            Some((
                i64::try_from(degree).ok()?.checked_sub(offset)?,
                c.mul(&inverse),
            ))
        })
        .collect()
}

fn subtract_mode(
    terms: &mut BTreeMap<i64, Elem>,
    degree: i64,
    coefficient: &Elem,
) {
    let value = terms
        .remove(&degree)
        .unwrap_or_else(Elem::zero)
        .sub(coefficient);
    if !value.is_zero() {
        terms.insert(degree, value);
    }
}

/// General rational multipliers at normal finite places. Once the normal
/// denominator is bounded, the degree-dominant polynomial case is solved
/// by leading terms. A simple-pole primitive over Q(x) also supports
/// leading-term cancellation by bounding resonances at infinity.
fn rational_normal(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<Elem> {
    let bound = normal_denominator(a, b, level, tower, budget, &[])?;
    // Substitute y=P/q, obtaining P' + (a - q'/q) P = b*q.
    let q = Elem::ratio(level, bound, vec![Elem::one()])?;
    let slope = a.sub(&q.deriv(tower).mul(&q.inv()?)).embed(level);
    let rhs = b.mul(&q).embed(level);
    let (slope_num, slope_den) = slope.parts()?;
    let (rhs_num, rhs_den) = rhs.parts()?;
    let gcd = poly::gcd(slope_den, rhs_den);
    let scale_a = poly::exact_div(rhs_den, &gcd)?;
    let scale_b = poly::exact_div(slope_den, &gcd)?;
    let derivative_factor = poly::mul(slope_den, &scale_a);
    let multiplier = poly::mul(slope_num, &scale_a);
    let mut target = poly::mul(rhs_num, &scale_b);
    if poly::degree(&multiplier) <= poly::degree(&derivative_factor) {
        if level != 2 || !matches!(tower.kind(level), Kind::Log | Kind::Primitive) {
            return None;
        }
        let (_, rate) = tower.monomial(level);
        let answer = super::primitive_rational::solve(
            &derivative_factor,
            &multiplier,
            &target,
            &rate,
            MAX_DEGREE,
        )?;
        return Some(Elem::ratio(level, answer, vec![Elem::one()])?.mul(&q.inv()?));
    }
    let multiplier_degree = poly::degree(&multiplier)?;
    let inverse = multiplier.last()?.inv()?;
    let mut answer = Vec::new();
    while let Some(degree) = poly::degree(&target) {
        spend(budget)?;
        let k = degree.checked_sub(multiplier_degree)?;
        if k > MAX_DEGREE {
            return None;
        }
        let mut term = vec![Elem::zero(); k];
        term.push(target.last()?.mul(&inverse));
        let derivative = poly::derivative_x(&term, level, tower);
        let step = poly::add(
            &poly::mul(&term, &multiplier),
            &poly::mul(&derivative, &derivative_factor),
        );
        target = poly::sub(&target, &step);
        if poly::degree(&target).is_some_and(|remaining| remaining >= degree) {
            return None;
        }
        answer = poly::add(&answer, &term);
    }
    Some(Elem::ratio(level, answer, vec![Elem::one()])?.mul(&q.inv()?))
}

/// Universal denominator at the normal finite places of the current
/// generator. The caller supplies its special-place polynomial when
/// those valuations are being handled independently.
pub(super) fn normal_denominator(
    a: &Elem,
    b: &Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
    special: &[Elem],
) -> Option<Vec<Elem>> {
    let (a_num, a_den) = a.parts()?;
    let (_, b_den) = b.parts()?;
    let mut bound = vec![Elem::one()];
    let mut add_factor = |factor: &[Elem], a_order: usize, b_order: usize| -> Option<()> {
        spend(budget)?;
        let normal;
        let factor = if special.is_empty() {
            factor
        } else {
            normal = poly::exact_div(factor, &poly::checked_gcd(factor, special)?)?;
            &normal
        };
        if poly::degree(factor)? == 0 {
            return Some(());
        }
        let derivative = poly::derivative_x(factor, level, tower);
        // The valuation bounds require every remaining place to be normal.
        let inverse = poly::inverse_mod(&derivative, factor)?;
        let default = b_order.saturating_sub(a_order.max(1));
        append_power(&mut bound, factor, default)?;
        if a_order == 1 {
            let cofactor = poly::exact_div(a_den, factor)?;
            let inverse_cofactor = poly::inverse_mod(&cofactor, factor)?;
            let numerator = poly::mul(a_num, &poly::mul(&inverse, &inverse_cofactor));
            let residue = poly::divrem(&numerator, factor)?.1;
            let minimal = residue_polynomial(&residue, factor)?;
            for root in rational_roots_of(&minimal)? {
                if root.is_positive() && root.is_integer() {
                    let order = root.to_integer().to_usize()?.saturating_sub(default);
                    if order > 0 {
                        let shifted = poly::sub(&residue, &[Elem::from_q(&root)]);
                        let resonant = poly::checked_gcd(factor, &shifted)?;
                        append_power(&mut bound, &resonant, order)?;
                    }
                }
            }
        }
        Some(())
    };
    let mut b_parts = squarefree_by_multiplicity(b_den)?;
    for (mut a_factor, a_order) in squarefree_by_multiplicity(a_den)? {
        for (b_factor, b_order) in &mut b_parts {
            let intersection = poly::checked_gcd(&a_factor, b_factor)?;
            add_factor(&intersection, a_order, *b_order)?;
            a_factor = poly::exact_div(&a_factor, &intersection)?;
            *b_factor = poly::exact_div(b_factor, &intersection)?;
        }
        add_factor(&a_factor, a_order, 0)?;
    }
    for (b_factor, order) in b_parts {
        add_factor(&b_factor, 0, order)?;
    }

    Some(bound)
}

fn squarefree_by_multiplicity(denominator: &[Elem]) -> Option<Vec<(Vec<Elem>, usize)>> {
    let mut repeated = poly::checked_gcd(denominator, &poly::formal_derivative(denominator))?;
    let mut layer = poly::exact_div(denominator, &repeated)?;
    let mut result = Vec::new();
    for order in 1..=denominator.len() {
        if poly::degree(&layer)? == 0 {
            return Some(result);
        }
        let next = poly::checked_gcd(&layer, &repeated)?;
        let exact = poly::exact_div(&layer, &next)?;
        if poly::degree(&exact)? > 0 {
            result.push((exact, order));
        }
        repeated = poly::exact_div(&repeated, &next)?;
        layer = next;
    }
    None
}

fn append_power(
    bound: &mut Vec<Elem>,
    factor: &[Elem],
    order: usize,
) -> Option<()> {
    let degree = poly::degree(factor)?;
    if degree == 0 {
        return Some(());
    }
    if degree
        .checked_mul(order)?
        .checked_add(poly::degree(bound)?)?
        > MAX_DEGREE
    {
        return None;
    }
    for _ in 0..order {
        *bound = poly::mul(bound, factor);
    }
    Some(())
}

fn primitive_block(
    a: &Elem,
    rate: &Elem,
    b: &[Elem],
) -> Option<Elem> {
    let b = b.iter().map(as_fraction).collect::<Option<Vec<_>>>()?;
    let solution =
        rational_rde::primitive_block(&as_fraction(a)?, &as_fraction(rate)?, &b, MAX_DEGREE)
            .ok()??;
    let polynomial = solution
        .into_iter()
        .map(from_fraction)
        .collect::<Option<Vec<_>>>()?;
    Elem::ratio(2, polynomial, vec![Elem::one()])
}

pub(super) fn as_fraction(element: &Elem) -> Option<Frac> {
    let mut term = element;
    while term.depth() > 1 {
        let (num, den) = term.parts()?;
        match (num, den) {
            | ([], _) => return Some(Frac::zero()),
            | ([coefficient], [unit]) if unit.is_one() => term = coefficient,
            | _ => return None,
        }
    }
    let at_x = term.embed(1);
    let (num, den) = at_x.parts()?;
    let coefficients = |part: &[Elem]| part.iter().map(Coeff::as_q).collect::<Option<Vec<Q>>>();
    Frac::new(&coefficients(num)?, &coefficients(den)?)
}

pub(super) fn from_fraction(value: Frac) -> Option<Elem> {
    Elem::ratio(
        1,
        value.num.into_iter().map(Elem::Const).collect(),
        value.den.into_iter().map(Elem::Const).collect(),
    )
}

fn spend(budget: &mut usize) -> Option<()> {
    *budget = budget.checked_sub(1)?;
    if (*budget).is_multiple_of(16) {
        crate::cancellation::checkpoint().ok()?;
    }
    Some(())
}

fn in_level(
    level: usize,
    degree: usize,
    coefficient: Elem,
) -> Option<Elem> {
    if degree > MAX_DEGREE {
        return None;
    }
    let mut out = vec![Elem::zero_at(level - 1); degree];
    out.push(coefficient);
    Elem::ratio(level, out, vec![Elem::one_at(level - 1)])
}

/// A normal factor V of multiplicity m reduces by B/V^(m-1) where
/// B*U*D(V)*(1-m) = N (mod V), d = U*V^m and b = N/d. Terms from a*y
/// have lower multiplicity because a is polynomial in this generator.
/// A squarefree remainder needs a separate solver.
pub(super) fn normal_reduce(
    a: &Elem,
    mut b: Elem,
    level: usize,
    tower: &Tower,
    budget: &mut usize,
) -> Option<(Elem, Elem)> {
    let mut answer = Elem::zero_at(level);
    loop {
        spend(budget)?;
        let (numerator, denominator) = b.parts()?;
        let degree = poly::degree(denominator)?;
        if degree == 0 {
            return Some((answer, b));
        }
        if degree > MAX_DEGREE {
            return None;
        }
        let (multiplicity, factor) = highest_multiplicity(denominator)?;
        if multiplicity < 2 {
            return Some((answer, b));
        }
        let mut power = vec![Elem::one_at(level - 1)];
        for _ in 1..multiplicity {
            power = poly::mul(&power, &factor);
        }
        let cofactor = poly::exact_div(denominator, &poly::mul(&power, &factor))?;
        let derivative = poly::derivative_x(&factor, level, tower);
        let factor_weight = Elem::from_q(&Q::from_integer(
            (-i64::try_from(multiplicity - 1).ok()?).into(),
        ));
        let divisor = poly::scale(&poly::mul(&cofactor, &derivative), &factor_weight);
        let inverse = poly::inverse_mod(&divisor, &factor)?;
        let remainder = poly::divrem(&poly::mul(numerator, &inverse), &factor)?.1;
        let term = Elem::ratio(level, remainder, power)?;
        b = b.sub(&term.deriv(tower).add(&a.mul(&term)));
        answer = answer.add(&term);
        if poly::degree(b.parts()?.1)? >= degree {
            return None;
        }
    }
}

/// Reduces repeated normal poles of an integrand before residue analysis.
pub(super) fn hermite_normal(
    b: Elem,
    level: usize,
    tower: &Tower,
) -> Option<(Elem, Elem)> {
    let mut budget = MAX_STEPS;
    normal_reduce(&Elem::zero(), b, level, tower, &mut budget)
}

/// The product of factors of highest multiplicity. Repeated gcds remove
/// one copy of each factor per step, avoiding irreducible factorization of
/// polynomials over nested coefficient fields.
fn highest_multiplicity(denominator: &[Elem]) -> Option<(usize, Vec<Elem>)> {
    let mut current = denominator.to_vec();
    for multiplicity in 1..=denominator.len() {
        let smaller = poly::gcd(&current, &poly::formal_derivative(&current));
        if poly::degree(&smaller)? == 0 {
            return Some((multiplicity, current));
        }
        current = smaller;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primitive_rational_multiplier_accounts_for_three_place_resonances() {
        let mut tower = Tower::with_variable();
        let x = Elem::gen_at(1);
        let x_inverse = x.inv().unwrap();
        tower.push(Kind::Log, Elem::zero_at(1), x_inverse.clone());
        let t = Elem::gen_at(2);
        let inverse = t.add(&x).inv().unwrap();
        let two = Elem::from_q(&Q::from_integer(2.into()));
        let four = Elem::from_q(&Q::from_integer(4.into()));
        let fixtures = [
            // Horizontal infinity: D(t^4) and a*t^4 have cancelling leaders.
            (
                inverse.mul(&x_inverse).mul(&four.neg()),
                t.pow_i(4).unwrap(),
            ),
            // Finite vertical place x=0: D(x^-2) cancels (2/x)*x^-2.
            (inverse.add(&x_inverse.mul(&two)), x.pow_i(-2).unwrap()),
            // Vertical infinity: the multiplier cancels the growth of D(x^2).
            (
                inverse.pow_i(4).unwrap().sub(&x_inverse.mul(&two)),
                x.pow_i(2).unwrap(),
            ),
        ];
        for (slope, expected) in fixtures {
            let rhs = expected.deriv(&tower).add(&slope.mul(&expected));
            let actual = solve(&slope, &rhs, 2, &tower).unwrap();
            assert!(actual.sub(&expected).is_zero());
        }
    }

    #[test]
    fn exponential_laurent_resonance_can_enlarge_support() {
        let mut tower = Tower::with_variable();
        tower.push(Kind::Exp, Elem::one_at(1), Elem::zero_at(1));
        let t = Elem::gen_at(2);
        let t_inverse = t.inv().unwrap();
        let one = Elem::one_at(2);
        let lower = solve(&t.add(&one), &one, 2, &tower).unwrap();
        let upper = solve(&t_inverse.sub(&one), &one, 2, &tower).unwrap();
        assert!(lower.sub(&t_inverse).is_zero());
        assert!(upper.sub(&t).is_zero());
    }
}
