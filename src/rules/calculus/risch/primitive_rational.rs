//! Polynomial Risch equations with rational multipliers on Q(x)(t),
//! where t is primitive and its rational derivative has only simple poles
//! at finite places and at infinity (as a differential). The horizontal
//! denominator has already been removed by the normal-place bound.
//!
//! Here D preserves t-degree. A solution exceeding the RHS degree by more
//! than one has a homogeneous leading coefficient. Dividing the next
//! equation by that coefficient imposes a rational exactness condition
//! linear in the unknown degree. This condition determines at most one
//! extra candidate, since t has no rational primitive for its derivative.
//! At each vertical place, comparing the highest t-power in the leading
//! pole term bounds the poles of all coefficients simultaneously.

use num_traits::Signed;
use num_traits::ToPrimitive;

use super::Q;
use super::alg;
use super::elem::Coeff;
use super::elem::Elem;
use super::poly;
use super::solve::solve_field;
use super::tower::Tower;
use super::tower_rde;
use crate::rules::calculus::algebraic_field as x;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::poly::univariate;
use crate::rules::poly::univariate::QPoly;

type Bivariate = Vec<QPoly>;

const MAX_MATRIX_ENTRIES: usize = 262_144;

/// The identity is `a*D(y) + b*y = c`, where y is polynomial in t.
pub(super) fn solve(
    a: &[Elem],
    b: &[Elem],
    c: &[Elem],
    rate: &Elem,
    max_degree: usize,
) -> Option<Vec<Elem>> {
    if c.is_empty() {
        return Some(Vec::new());
    }
    let rate = tower_rde::as_fraction(rate)?;
    if rate.is_zero()
        || rate.den.len().saturating_sub(1) > max_degree
        || rate.num.len() >= rate.den.len()
        || poly::degree(&x::gcd(&rate.den, &x::derivative(&rate.den)))? > 0
    {
        return None;
    }
    let coefficients = |p: &[Elem]| {
        p.iter()
            .map(tower_rde::as_fraction)
            .collect::<Option<Vec<_>>>()
    };
    let (a, b, c) = (coefficients(a)?, coefficients(b)?, coefficients(c)?);
    let mut common = vec![Q::one()];
    for value in a.iter().chain(&b).chain(&c) {
        common = x::mul(
            &x::div_exact(&common, &x::gcd(&common, &value.den))?,
            &value.den,
        );
        if common.len().max(value.num.len()).saturating_sub(1) > max_degree {
            return None;
        }
    }
    let clear = |p: &[Frac]| {
        p.iter()
            .map(|value| Some(x::mul(&value.num, &x::div_exact(&common, &value.den)?)))
            .collect::<Option<Bivariate>>()
    };
    if a.len().max(b.len()).max(c.len()).saturating_sub(1) > max_degree {
        return None;
    }
    let t_degree = horizontal_degree(&a, &b, &c, &rate, max_degree)?;
    let (a, b, c) = (clear(&a)?, clear(&b)?, clear(&c)?);
    let (denominator, x_degree) = vertical_bound(&a, &b, &c, max_degree)?;
    let result = polynomial_system(&a, &b, &c, &rate, &denominator, t_degree, x_degree)?;
    result
        .iter()
        .map(|num| tower_rde::from_fraction(Frac::new(poly::trim_ref(num), &denominator)?))
        .collect()
}

pub(super) fn horizontal_degree(
    a: &[Frac],
    b: &[Frac],
    c: &[Frac],
    rate: &Frac,
    max_degree: usize,
) -> Option<usize> {
    let rhs_relative_degree = i64::try_from(c.len()).ok()? - i64::try_from(a.len()).ok()?;
    if b.len() > a.len() {
        return c
            .len()
            .checked_sub(b.len())
            .filter(|&degree| degree <= max_degree);
    }
    // Coefficient of 1/t in b/a, including the first correction from a.
    let a_top = a.last()?;
    let b_top = if b.len() == a.len() {
        b.last()
    } else {
        None
    };
    let index = a.len().checked_sub(2);
    let mut next = index
        .and_then(|index| b.get(index))
        .cloned()
        .unwrap_or_else(Frac::zero);
    if let Some((b_top, a_next)) = b_top.zip(index.and_then(|index| a.get(index))) {
        next = next.sub(&b_top.div(a_top)?.mul(a_next)?)?;
    }
    let next = next.div(a_top)?;
    let resonance = degree_resonance(next, rate, max_degree)?;
    let bound = usize::try_from(rhs_relative_degree.saturating_add(1).max(0)).ok()?;
    let bound = bound.max(resonance.unwrap_or(0));
    (bound <= max_degree).then_some(bound)
}

fn degree_resonance(
    a: Frac,
    rate: &Frac,
    max_degree: usize,
) -> super::CheckedSearch<usize> {
    let a = rational_residue_part(a)?;
    let rate = rational_residue_part(rate.clone())?;
    let slope = x::mul(&a.num, &rate.den);
    let rate = x::mul(&rate.num, &a.den);
    let index = rate.iter().position(|coefficient| !coefficient.is_zero())?;
    let zero = Q::zero();
    let candidate = -slope.get(index).unwrap_or(&zero) / rate.get(index)?;
    if !candidate.is_integer()
        || candidate.is_negative()
        || !x::add(&slope, &x::scale(&rate, &candidate)).is_empty()
    {
        return Some(None);
    }
    let degree = candidate.to_integer().to_usize()?;
    (degree <= max_degree).then_some(Some(degree))
}

fn rational_residue_part(a: Frac) -> Option<Frac> {
    let at_x = tower_rde::from_fraction(a)?;
    let (num, den) = at_x.parts()?;
    let proper = poly::divrem(num, den)?.1;
    let (_, remaining, den) = alg::hermite(&proper, den, 1, &Tower::with_variable())?;
    let proper = poly::divrem(&remaining, &den)?.1;
    tower_rde::as_fraction(&Elem::ratio(1, proper, den)?)
}

/// Initial term of a nonzero polynomial in t at a vertical place. Only
/// its highest t-power is needed for deciding a pole resonance.
struct Initial {
    order: i64,
    t_degree: usize,
    coefficient: QPoly,
}

fn initial(
    f: &[QPoly],
    mut leading: impl FnMut(&[Q]) -> Option<(i64, QPoly)>,
) -> Option<Initial> {
    let mut result: Option<Initial> = None;
    for (t_degree, coefficient) in f.iter().enumerate().rev().filter(|(_, c)| !c.is_empty()) {
        let (order, coefficient) = leading(coefficient)?;
        if result.as_ref().is_none_or(|current| order < current.order) {
            result = Some(Initial {
                order,
                t_degree,
                coefficient,
            });
        }
    }
    result
}

fn finite_leading(
    coefficient: &[Q],
    factor: &[Q],
) -> Option<(i64, QPoly)> {
    let mut unit = coefficient.to_vec();
    let mut order = 0;
    while let Some(quotient) = x::div_exact(&unit, factor) {
        unit = quotient;
        order += 1;
    }
    Some((order, x::rem(&unit, factor)?))
}

fn vertical_bound(
    a: &[QPoly],
    b: &[QPoly],
    c: &[QPoly],
    max_degree: usize,
) -> Option<(QPoly, usize)> {
    let content = a
        .iter()
        .fold(Vec::new(), |gcd, coefficient| x::gcd(&gcd, coefficient));
    if poly::degree(&content)? > max_degree {
        return None;
    }
    let mut denominator = vec![Q::one()];
    for (factor, _) in univariate::factor_checked(&content)?.1 {
        crate::cancellation::checkpoint().ok()?;
        let factor = factor.into_iter().map(Q::from_integer).collect::<Vec<_>>();
        let leading = |p: &[Q]| finite_leading(p, &factor);
        let a = initial(a, leading)?;
        let b = if b.is_empty() {
            None
        } else {
            Some(initial(b, leading)?)
        };
        let c = initial(c, leading)?;
        let order = pole_order(&a, b.as_ref(), &c, &factor, false, max_degree)?;
        let factor_degree = poly::degree(&factor)?;
        if usize::try_from(order)
            .ok()?
            .checked_mul(factor_degree)?
            .checked_add(poly::degree(&denominator)?)?
            > max_degree
        {
            return None;
        }
        denominator = x::mul(&denominator, &x::pow(&factor, order));
    }
    let leading = |p: &[Q]| {
        Some((
            -i64::try_from(poly::degree(p)?).ok()?,
            vec![p.last()?.clone()],
        ))
    };
    let a = initial(a, leading)?;
    let b = if b.is_empty() {
        None
    } else {
        Some(initial(b, leading)?)
    };
    let c = initial(c, leading)?;
    let local_parameter = [Q::zero(), Q::one()];
    let infinity = pole_order(&a, b.as_ref(), &c, &local_parameter, true, max_degree)?;
    let degree = poly::degree(&denominator)?.checked_add(usize::try_from(infinity).ok()?)?;
    (degree <= max_degree).then_some((denominator, degree))
}

fn pole_order(
    a: &Initial,
    b: Option<&Initial>,
    c: &Initial,
    local_parameter: &[Q],
    infinity: bool,
    max_degree: usize,
) -> Option<u32> {
    // At infinity substitute x=1/z and multiply the normalized equation
    // by -1/z^2 so the coefficient of d/dz is again one.
    let shift = if infinity { -2 } else { 0 };
    let order_b = b.map(|b| b.order - a.order + shift);
    let order_c = c.order - a.order + shift;
    let bound = order_b.unwrap_or(-1).min(-1).saturating_sub(order_c);
    let mut bound = u32::try_from(bound.max(0)).ok()?;
    if let Some(b) = b.filter(|b| order_b == Some(-1) && b.t_degree == a.t_degree) {
        let divisor = x::mul(&a.coefficient, &x::derivative(local_parameter));
        let inverse = x::inverse_mod(&divisor, local_parameter)?;
        let residue = x::rem(&x::mul(&b.coefficient, &inverse), local_parameter)?;
        if let [value] = residue.as_slice() {
            let value = if infinity {
                -value
            } else {
                value.clone()
            };
            if value.is_integer() && value.is_positive() {
                bound = bound.max(value.to_integer().to_u32()?);
            }
        }
    }
    (usize::try_from(bound).ok()? <= max_degree).then_some(bound)
}

fn polynomial_system(
    a: &[QPoly],
    b: &[QPoly],
    c: &[QPoly],
    rate: &Frac,
    denominator: &[Q],
    t_degree: usize,
    x_degree: usize,
) -> Option<Bivariate> {
    // Substitute y=P/u and multiply by u^2*den(rate).
    let scale = |p: &[QPoly], factor: &[Q]| {
        p.iter()
            .map(|coefficient| x::mul(coefficient, factor))
            .collect::<Bivariate>()
    };
    let denom = x::mul(denominator, &rate.den);
    let x_derivative = scale(a, &denom);
    let t_derivative = scale(a, &x::mul(denominator, &rate.num));
    let mut multiplier = scale(b, &denom);
    let correction = scale(a, &x::mul(&x::derivative(denominator), &rate.den));
    multiplier.resize(multiplier.len().max(correction.len()), Vec::new());
    for (coefficient, correction) in multiplier.iter_mut().zip(correction) {
        *coefficient = x::sub(coefficient, &correction);
    }
    let rhs = scale(c, &x::mul(denominator, &denom));
    let operators = [&x_derivative, &t_derivative, &multiplier];
    let row_width = operators
        .iter()
        .flat_map(|p| p.iter())
        .map(Vec::len)
        .max()?
        .checked_add(x_degree)?
        .max(rhs.iter().map(Vec::len).max()?);
    let row_blocks = operators
        .iter()
        .map(|p| p.len())
        .max()?
        .checked_add(t_degree)?
        .max(rhs.len());
    let x_count = x_degree.checked_add(1)?;
    let columns = x_count.checked_mul(t_degree.checked_add(1)?)?;
    let rows = row_width.checked_mul(row_blocks)?;
    if rows.checked_mul(columns)? > MAX_MATRIX_ENTRIES {
        return None;
    }
    let mut matrix = vec![vec![Q::zero(); columns]; rows];
    let mut values = vec![Q::zero(); rows];
    for (j, coefficients) in rhs.into_iter().enumerate() {
        let start = j * row_width;
        values[start..start + coefficients.len()].clone_from_slice(&coefficients);
    }
    for j in 0..=t_degree {
        crate::cancellation::checkpoint().ok()?;
        let weight_j = Q::from_integer(j.into());
        for k in 0..x_count {
            let column = j * x_count + k;
            let mut add = |polynomial: &[QPoly], t_power: usize, x_power: usize, weight: &Q| {
                for (i, coefficient) in polynomial.iter().enumerate() {
                    let row = (t_power + i) * row_width + x_power;
                    for (shift, value) in coefficient.iter().enumerate() {
                        matrix[row + shift][column] += weight * value;
                    }
                }
            };
            add(&multiplier, j, k, &Q::one());
            if k > 0 {
                add(&x_derivative, j, k - 1, &Q::from_integer(k.into()));
            }
            if j > 0 {
                add(&t_derivative, j - 1, k, &weight_j);
            }
        }
    }
    let solution = solve_field(&mut matrix, &mut values, columns)?;
    Some(solution.chunks_exact(x_count).map(<[Q]>::to_vec).collect())
}
