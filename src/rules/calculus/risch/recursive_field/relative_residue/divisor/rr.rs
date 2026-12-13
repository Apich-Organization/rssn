//! The complete degree-zero Riemann--Roch section for these finite
//! unramified fibers and the single, totally ramified infinity.

use super::BigUint;
use super::Divisor;
use super::Exact;
use super::FieldError;
use super::Polynomial;
use super::Q;
use super::RiemannRoch;
use super::Value;
use super::checkpoint;
use super::normal;
use super::poly;
use super::solve;
use crate::rules::calculus::risch::elem::Coeff;
use num_traits::ToPrimitive as _;

const MAX_WIDTH: usize = 192;
const MAX_ROWS: usize = 8192;
const MAX_JET: usize = 128;

pub(super) fn solve(
    divisor: &Divisor<'_>,
    multiple: &BigUint,
) -> Exact<Option<RiemannRoch>> {
    let Some(section) = Section::new(divisor, multiple)? else {
        return Ok(None);
    };
    if section.basis.is_empty() {
        return Ok(Some(RiemannRoch::Empty(Vec::new())));
    }
    let dim = section.basis.len();
    let Some(kernel) = solve::null_vector_field(&mut section.rows.clone(), dim) else {
        return Err(FieldError::Arithmetic);
    };
    let Some(kernel) = kernel else {
        let rows = independent_rows(&section.rows, dim)?;
        return Ok(Some(RiemannRoch::Empty(rows)));
    };
    for row in &section.rows {
        let dot = row
            .iter()
            .zip(&kernel)
            .try_fold(Value::zero(), |sum, (a, b)| sum.sum(&a.product(b)?))?;
        if !dot.is_zero() {
            return Err(FieldError::Arithmetic);
        }
    }
    let mut numerator = vec![Vec::new(); divisor.rank];
    for ((y_power, t_power), coefficient) in section.basis.into_iter().zip(kernel) {
        if coefficient.is_zero() {
            continue;
        }
        numerator[y_power].resize(t_power + 1, Value::zero());
        numerator[y_power][t_power] = coefficient;
    }
    let numerator = numerator
        .into_iter()
        .map(|polynomial| divisor.base.fraction(polynomial, vec![Value::one()]))
        .collect::<Exact<Vec<_>>>()?;
    let candidate = divisor
        .field
        .coefficients(numerator)?
        .quotient(&section.denominator)?;
    if candidate.is_zero() {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(RiemannRoch::Principal(candidate)))
}

pub(super) fn check_empty(
    divisor: &Divisor<'_>,
    multiple: &BigUint,
    rows: &[usize],
) -> Exact<bool> {
    let Some(section) = Section::new(divisor, multiple)? else {
        return Ok(false);
    };
    let dim = section.basis.len();
    if rows.len() != dim {
        return Ok(false);
    }
    if dim == 0 {
        return Ok(true);
    }
    let Some(mut matrix) = rows
        .iter()
        .map(|&row| section.rows.get(row).cloned())
        .collect::<Option<Vec<_>>>()
    else {
        return Ok(false);
    };
    let rhs = vec![Value::zero(); dim];
    Ok(solve::solve_square_columns(&mut matrix, [rhs]).is_some())
}

struct Section {
    denominator: Value,
    basis: Vec<(usize, usize)>,
    rows: Vec<Polynomial>,
}

impl Section {
    fn new(
        divisor: &Divisor<'_>,
        multiple: &BigUint,
    ) -> Exact<Option<Self>> {
        let Some(multiple) = multiple.to_i64().filter(|&value| value > 0) else {
            return Ok(None);
        };
        let mut denominator = Value::one();
        let mut denominator_degree = 0i64;
        let mut shifts = Vec::new();
        for fiber in &divisor.fibers {
            let min = fiber
                .orders
                .iter()
                .map(|order| order.multiplicity)
                .min()
                .ok_or(FieldError::Arithmetic)?;
            let shift = min
                .checked_neg()
                .and_then(|order| order.max(0).checked_mul(multiple))
                .ok_or(FieldError::Arithmetic)?;
            let degree =
                i64::try_from(fiber.factor.len() - 1).map_err(|_| FieldError::Arithmetic)?;
            denominator_degree = denominator_degree
                .checked_add(shift.checked_mul(degree).ok_or(FieldError::Arithmetic)?)
                .ok_or(FieldError::Arithmetic)?;
            if denominator_degree > 512 || shift > MAX_JET as i64 {
                return Ok(None);
            }
            let factor = divisor
                .base
                .fraction(fiber.factor.clone(), vec![Value::one()])?;
            denominator = denominator.product(&factor.power(shift)?)?;
            shifts.push(shift);
        }
        let rank = i64::try_from(divisor.rank).map_err(|_| FieldError::Arithmetic)?;
        let ymax = i64::try_from(divisor.radicand.len() - 1).map_err(|_| FieldError::Arithmetic)?;
        let pole_limit = rank
            .checked_mul(denominator_degree)
            .and_then(|part| {
                multiple
                    .checked_mul(divisor.infinity)
                    .and_then(|bound| part.checked_sub(bound))
            })
            .ok_or(FieldError::Arithmetic)?;
        // At the single infinity the y powers have distinct valuations
        // modulo n, since gcd(n, deg h)=1. No leading cancellation can
        // relax one of these polynomial coefficient degree bounds.
        let mut basis = Vec::new();
        for y in 0..rank {
            let degree = (pole_limit - y * ymax).div_euclid(rank);
            let Ok(length) = usize::try_from(degree + 1) else {
                continue;
            };
            if basis.len().saturating_add(length) > MAX_WIDTH {
                return Ok(None);
            }
            for t in 0..length {
                basis.push((y as usize, t));
            }
        }
        if basis.is_empty() {
            return Ok(Some(Self {
                denominator,
                basis,
                rows: Vec::new(),
            }));
        }
        let mut rows = Vec::new();
        for (fiber, shift) in divisor.fibers.iter().zip(shifts) {
            checkpoint()?;
            let levels = fiber
                .orders
                .iter()
                .map(|order| {
                    order
                        .multiplicity
                        .checked_mul(multiple)
                        .and_then(|m| m.checked_add(shift))
                        .and_then(|order| usize::try_from(order).ok())
                        .ok_or(FieldError::Arithmetic)
                })
                .collect::<Exact<Vec<_>>>()?;
            let precision = levels.iter().copied().max().unwrap_or(0);
            if precision > MAX_JET
                || precision
                    .saturating_mul(basis.len())
                    .saturating_mul(fiber.algebra.dimension())
                    > 260_000
            {
                return Ok(None);
            }
            if precision == 0 {
                continue;
            }
            let t = local_parameter(&fiber.factor, precision)?;
            let mut h = evaluate_series(&divisor.radicand, &t, &fiber.factor, precision)?;
            let inverse = poly::inverse_mod(&h[0], &fiber.factor).ok_or(FieldError::Arithmetic)?;
            for coefficient in &mut h {
                *coefficient = multiply(coefficient, &inverse, &fiber.factor)?;
            }
            if h[0] != [Value::one()] {
                return Err(FieldError::InvalidRelation);
            }
            let highest = basis.iter().map(|(_, t)| *t).max().unwrap_or(0);
            let mut t_powers = vec![constant_series(precision, Value::one())];
            for power in 0..highest {
                t_powers.push(series_mul(&t_powers[power], &t, &fiber.factor, precision)?);
            }
            let y_units = (0..divisor.rank)
                .map(|power| {
                    let power = Q::new(power.into(), divisor.rank.into());
                    unit_power(&h, &power, &fiber.factor)
                })
                .collect::<Exact<Vec<_>>>()?;
            let charts = basis
                .iter()
                .map(|&(y, t)| series_mul(&t_powers[t], &y_units[y], &fiber.factor, precision))
                .collect::<Exact<Vec<_>>>()?;
            for (order, limit) in fiber.orders.iter().zip(levels) {
                if rows
                    .len()
                    .saturating_add(limit.saturating_mul(fiber.algebra.dimension()))
                    > MAX_ROWS
                {
                    return Ok(None);
                }
                for level in 0..limit {
                    let mut block =
                        vec![vec![Value::zero(); basis.len()]; fiber.algebra.dimension()];
                    for (column, ((y, _), chart)) in basis.iter().zip(&charts).enumerate() {
                        if chart[level].is_empty() {
                            continue;
                        }
                        let mut local = vec![Vec::new(); divisor.rank];
                        local[*y].clone_from(&chart[level]);
                        let projection = fiber.algebra.product(&local, &order.projector)?;
                        let degree = fiber.factor.len() - 1;
                        for (i, power) in projection.into_iter().enumerate() {
                            for (j, coefficient) in power.into_iter().enumerate() {
                                block[i * degree + j][column] = coefficient;
                            }
                        }
                    }
                    rows.extend(
                        block
                            .into_iter()
                            .filter(|row| row.iter().any(|coefficient| !coefficient.is_zero())),
                    );
                }
            }
        }
        Ok(Some(Self {
            denominator,
            basis,
            rows,
        }))
    }
}

fn independent_rows(
    matrix: &[Polynomial],
    columns: usize,
) -> Exact<Vec<usize>> {
    let mut basis: Vec<(usize, Polynomial)> = Vec::new();
    let mut chosen = Vec::new();
    for (index, original) in matrix.iter().enumerate() {
        checkpoint()?;
        let mut row = original.clone();
        for (pivot, other) in &basis {
            let weight = row.get(*pivot).cloned().unwrap_or_else(Value::zero);
            row = poly::sub(&row, &poly::scale(other, &weight));
        }
        let Some(pivot) = poly::degree(&row) else {
            continue;
        };
        let inverse = row[pivot].reciprocal()?;
        basis.push((pivot, poly::scale(&row, &inverse)));
        chosen.push(index);
        if chosen.len() == columns {
            return Ok(chosen);
        }
    }
    Err(FieldError::Arithmetic)
}

type Series = Vec<Polynomial>;

fn local_parameter(
    factor: &[Value],
    precision: usize,
) -> Exact<Series> {
    let center = normal::remainder_mod(&[Value::zero(), Value::one()], factor)?;
    let inverse = poly::inverse_mod(&poly::formal_derivative(factor), factor)
        .ok_or(FieldError::Arithmetic)?;
    let mut series = vec![center];
    for degree in 1..precision {
        series.push(Vec::new());
        let mut error = evaluate_series(factor, &series, factor, degree + 1)?
            .pop()
            .ok_or(FieldError::Arithmetic)?;
        if degree == 1 {
            error = poly::sub(&error, &[Value::one()]);
        }
        series[degree] = poly::neg(&multiply(&error, &inverse, factor)?);
    }
    Ok(series)
}

fn constant_series(
    precision: usize,
    value: Value,
) -> Series {
    let mut output = vec![Vec::new(); precision];
    output[0] = if value.is_zero() {
        Vec::new()
    } else {
        vec![value]
    };
    output
}

fn evaluate_series(
    polynomial: &[Value],
    at: &[Polynomial],
    modulus: &[Value],
    precision: usize,
) -> Exact<Series> {
    let mut series = vec![Vec::new(); precision];
    for coefficient in polynomial.iter().rev() {
        series = series_mul(&series, at, modulus, precision)?;
        series[0] = poly::add(&series[0], std::slice::from_ref(coefficient));
    }
    Ok(series)
}

fn series_mul(
    lhs: &[Polynomial],
    rhs: &[Polynomial],
    modulus: &[Value],
    precision: usize,
) -> Exact<Series> {
    let mut output = vec![Vec::new(); precision];
    for (i, a) in lhs
        .iter()
        .enumerate()
        .take(precision)
        .filter(|(_, row)| !row.is_empty())
    {
        for (j, b) in rhs
            .iter()
            .enumerate()
            .take(precision - i)
            .filter(|(_, row)| !row.is_empty())
        {
            let product = multiply(a, b, modulus)?;
            output[i + j] = poly::add(&output[i + j], &product);
        }
    }
    Ok(output)
}

fn multiply(
    lhs: &[Value],
    rhs: &[Value],
    modulus: &[Value],
) -> Exact<Polynomial> {
    normal::remainder_mod(&poly::mul(lhs, rhs), modulus)
}

/// The unit series A^q satisfies A B' = q A' B and B(0)=1.
fn unit_power(
    input: &[Polynomial],
    power: &Q,
    modulus: &[Value],
) -> Exact<Series> {
    let mut output = vec![vec![Value::one()]];
    let plus_one = power + Q::one();
    for index in 1..input.len() {
        let mut coefficient = Vec::new();
        let degree = Q::from_integer(index.into());
        for order in 1..=index {
            let weight = (&plus_one * Q::from_integer(order.into()) - &degree) / &degree;
            let product = multiply(&input[order], &output[index - order], modulus)?;
            coefficient = poly::add(
                &coefficient,
                &poly::scale(&product, &Value::from_q(&weight)),
            );
        }
        output.push(coefficient);
    }
    Ok(output)
}
