//! Simultaneous Risch equations for the polynomial part of a tower of
//! independent primitives of rational differentials.
//!
//! For a polynomial P of total generator degree m, the top-degree equation
//! is `D_x P_m + a P_m = B_m`. If m is more than one above the RHS degree,
//! divide the next equation by a nonzero homogeneous rational solution.
//! Independence of the primitive differentials modulo rational exact
//! differentials then forces all partial derivatives of `P_m` to vanish.
//! Thus every needed degree is at most deg(B)+1. At a vertical pole the
//! generator derivations lower total degree and have at most a simple
//! pole. The highest total degree at the maximum pole order obeys the
//! ordinary scalar Risch bound. The same argument works in the x=1/z chart.

use std::collections::BTreeMap;

use super::super::Q;
use super::super::elem::Coeff;
use super::super::poly;
use super::super::rational_rde::degree_at_infinity;
use super::super::rational_rde::denominator;
use super::super::rational_rde::infinity_for_degree;
use super::super::rational_rde::lcm;
use super::super::solve::solve_field;
use crate::rules::calculus::algebraic_field as x;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::poly::univariate::QPoly;

pub(super) type Polynomial = BTreeMap<Vec<usize>, Frac>;

const MAX_CELLS: usize = 262_144;
const MAX_MONOMIALS: usize = 512;
const MAX_DEGREE: usize = 192;

pub(super) struct Solution {
    pub polynomial: Polynomial,
    pub base_log_derivative: Frac,
}

/// The inner None means the finite system was inconsistent. The outer
/// None means the bounds or the linear algebra were unavailable.
/// `allow_base_logs` admits an arbitrary proper squarefree rational
/// differential in degree zero. Such a differential is elementary over
/// algebraic constants by rational partial fractions.
pub(super) fn solve(
    a: &Frac,
    rates: &[Frac],
    rhs: &Polynomial,
    allow_base_logs: bool,
) -> super::super::CheckedSearch<Solution> {
    if rhs.is_empty() {
        return Some(Some(Solution {
            polynomial: Polynomial::new(),
            base_log_derivative: Frac::zero(),
        }));
    }
    let t_degree = rhs
        .keys()
        .map(|powers| powers.iter().sum::<usize>())
        .max()?;
    let t_bound = t_degree.checked_add(1)?;
    if t_bound > MAX_DEGREE {
        return None;
    }
    let mut rhs_den = vec![Q::one()];
    let mut right_degree = rhs.values().filter_map(degree_at_infinity).max()?;
    for value in rhs.values() {
        include_denominator(&mut rhs_den, &value.den)?;
    }
    let mut squarefree = vec![Q::one()];
    if allow_base_logs {
        // A pole elsewhere cannot be canceled: every pole of a rational
        // derivative has order at least two, while each rate is simple.
        for rate in rates {
            include_denominator(&mut rhs_den, &rate.den)?;
        }
        squarefree = x::div_exact(&rhs_den, &x::gcd(&rhs_den, &x::derivative(&rhs_den)))?;
        right_degree = right_degree.max(-1);
    }
    let q = denominator(a, &rhs_den, MAX_DEGREE).ok()?;
    let infinity = infinity_for_degree(a, right_degree, MAX_DEGREE).ok()?;
    let x_count = q.len().checked_add(infinity)?;
    if x_count > MAX_DEGREE + 1 {
        return None;
    }
    let monomials = monomials(rates.len(), t_bound)?;
    let auxiliary_count = squarefree.len().checked_sub(1)?;
    if x_count
        .checked_mul(monomials.len())?
        .checked_add(auxiliary_count)?
        > MAX_CELLS
    {
        return None;
    }

    // Solve with P=q*y so the unknown coefficients are polynomials in x.
    let multiplier = a.sub(&Frac::new(&x::derivative(&q), &q)?)?;
    let scaled_rhs = rhs
        .iter()
        .map(|(key, value)| Some((monomials.binary_search(key).ok()?, value.scale_poly(&q)?)))
        .collect::<Option<Vec<_>>>()?;
    let mut common = multiplier.den.clone();
    for coefficient in rates.iter().chain(scaled_rhs.iter().map(|(_, f)| f)) {
        include_denominator(&mut common, &coefficient.den)?;
    }
    include_denominator(&mut common, &squarefree)?;
    let clear = |f: &Frac| Some(x::mul(&f.num, &x::div_exact(&common, &f.den)?));
    let a = clear(&multiplier)?;
    let dr = rates.iter().map(clear).collect::<Option<Vec<_>>>()?;
    let auxiliary = x::mul(&q, &x::div_exact(&common, &squarefree)?);
    let rhs = scaled_rhs
        .iter()
        .map(|(index, f)| Some((*index, clear(f)?)))
        .collect::<Option<Vec<_>>>()?;

    let row_width = common
        .len()
        .max(a.len())
        .max(dr.iter().map(Vec::len).max().unwrap_or(0))
        .checked_add(x_count - 1)?
        .max(
            auxiliary
                .len()
                .saturating_add(auxiliary_count)
                .saturating_sub(1),
        )
        .max(rhs.iter().map(|(_, polynomial)| polynomial.len()).max()?);
    let polynomial_columns = x_count.checked_mul(monomials.len())?;
    let columns = polynomial_columns.checked_add(auxiliary_count)?;
    let rows = row_width.checked_mul(monomials.len())?;
    if rows.checked_mul(columns)? > MAX_CELLS {
        return None;
    }
    let mut matrix = vec![vec![Q::zero(); columns]; rows];
    let mut values = vec![Q::zero(); rows];
    for (index, wanted) in rhs {
        let row = index * row_width;
        values[row..row + wanted.len()].clone_from_slice(&wanted);
    }
    for (index, key) in monomials.iter().enumerate() {
        crate::cancellation::checkpoint().ok()?;
        let block = index * row_width;
        let shifted = lower_monomials(key, &monomials)?;
        for x_power in 0..x_count {
            let column = index * x_count + x_power;
            add_column(&mut matrix, column, block + x_power, &a, &Q::one());
            if x_power > 0 {
                let weight = Q::from_integer(x_power.into());
                add_column(&mut matrix, column, block + x_power - 1, &common, &weight);
            }
            for (variable, other, weight) in &shifted {
                add_column(
                    &mut matrix,
                    column,
                    other * row_width + x_power,
                    &dr[*variable],
                    weight,
                );
            }
        }
    }
    for power in 0..auxiliary_count {
        add_column(
            &mut matrix,
            polynomial_columns + power,
            power,
            &auxiliary,
            &Q::one(),
        );
    }
    let result = solve_field(&mut matrix, &mut values, columns);
    crate::cancellation::checkpoint().ok()?;
    let Some(result) = result else {
        return Some(None);
    };
    let mut solution = Polynomial::new();
    for (key, coefficients) in monomials
        .into_iter()
        .zip(result[..polynomial_columns].chunks_exact(x_count))
    {
        let value = Frac::new(poly::trim_ref(coefficients), &q)?;
        if !value.is_zero() {
            solution.insert(key, value);
        }
    }
    let base_log_derivative =
        Frac::new(poly::trim_ref(&result[polynomial_columns..]), &squarefree)?;
    Some(Some(Solution {
        polynomial: solution,
        base_log_derivative,
    }))
}

fn include_denominator(
    common: &mut QPoly,
    factor: &[Q],
) -> Option<()> {
    *common = lcm(common, factor).ok()?;
    (common.len().saturating_sub(1) <= MAX_DEGREE).then_some(())
}

fn add_column(
    rows: &mut [Vec<Q>],
    column: usize,
    start: usize,
    polynomial: &[Q],
    weight: &Q,
) {
    for (index, coefficient) in polynomial.iter().enumerate() {
        rows[start + index][column] += coefficient * weight;
    }
}

fn monomials(
    variables: usize,
    bound: usize,
) -> Option<Vec<Vec<usize>>> {
    fn append(
        key: &mut Vec<usize>,
        remaining: usize,
        bound: usize,
        output: &mut Vec<Vec<usize>>,
    ) -> Option<()> {
        if remaining == 0 {
            if output.len() == MAX_MONOMIALS {
                return None;
            }
            output.push(key.clone());
            return Some(());
        }
        for exponent in 0..=bound {
            key.push(exponent);
            append(key, remaining - 1, bound - exponent, output)?;
            key.pop();
        }
        Some(())
    }
    let mut output = Vec::new();
    append(&mut Vec::new(), variables, bound, &mut output)?;
    Some(output)
}

fn lower_monomials(
    key: &[usize],
    monomials: &[Vec<usize>],
) -> Option<Vec<(usize, usize, Q)>> {
    let mut out = Vec::new();
    let mut lowered = key.to_vec();
    for (variable, &power) in key.iter().enumerate() {
        if power > 0 {
            lowered[variable] = power - 1;
            let index = monomials.binary_search(&lowered).ok()?;
            out.push((variable, index, Q::from_integer(power.into())));
            lowered[variable] = power;
        }
    }
    Some(out)
}
