//! Trager norm factorization over an effective finite extension of a
//! rational function field in independent parameters.
//!
//! The arithmetic chart moves independent parameters below the finite
//! extensions. This is a ring/field isomorphism only. The original
//! derivation is neither replaced nor used for the norm factorization.
//!
//! [Trager, Algebraic Factoring and Rational Function Integration](https://www.cecm.sfu.ca/~mmonagan/teaching/TopicsinCA19/TragerFactor.pdf).

use super::super::Layer;
use super::super::Q;
use super::super::admission::Admission;
use super::super::arithmetic::coordinates;
use super::super::arithmetic::fraction_coordinates;
use super::super::check_polynomial;
use super::super::checkpoint;
use super::super::mapping::ArithmeticMap;
use super::super::mapping::generators;
use super::super::normal;
use super::super::poly;
use super::Exact;
use super::Field;
use super::FieldError;
use super::Polynomial;
use super::Value;
use super::over_rational_field;
use super::verify;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::solve;

const MAX_EXTENSION_DEGREE: usize = 32;
const MAX_NORM_DEGREE: usize = 96;
const MAX_SHIFTS: usize = 64;

pub(super) fn factor(
    field: &Field,
    polynomial: &[Value],
) -> Exact<Option<Vec<(Polynomial, u32)>>> {
    if generators(field)
        .iter()
        .all(|layer| matches!(layer.0.as_ref(), Layer::RationalFunction { .. }))
    {
        return over_rational_field(field, polynomial);
    }
    if Admission::prove(field)?.is_none() {
        return Ok(None);
    }
    let Some(chart) = Chart::new(field)? else {
        return Ok(None);
    };
    let Some(primitive) = Primitive::new(&chart)? else {
        return Ok(None);
    };
    let input = polynomial
        .iter()
        .map(|value| chart.forward.apply(value))
        .collect::<Exact<Vec<_>>>()?;
    let mut factors = Vec::new();
    for (block, order) in normal::square_free(&input)? {
        let Some(block_factors) = primitive.factor(&block)? else {
            return Ok(None);
        };
        for factor in block_factors {
            let original = factor
                .iter()
                .map(|coefficient| chart.backward.apply(coefficient))
                .collect::<Exact<Vec<_>>>()?;
            factors.push((original, order));
        }
    }
    let lead = polynomial
        .last()
        .ok_or(FieldError::InvalidRelation)?
        .reciprocal()?;
    verify(&poly::scale(polynomial, &lead), &factors)?;
    Ok(Some(factors))
}

struct Chart {
    rational: Field,
    algebraic: Vec<(Field, usize)>,
    degree: usize,
    forward: ArithmeticMap,
    backward: ArithmeticMap,
}

impl Chart {
    fn new(source: &Field) -> Exact<Option<Self>> {
        let layers = generators(source);
        let mut images = vec![Value::zero(); layers.len()];
        let mut originals = Vec::with_capacity(layers.len());
        let mut rational = Field::rationals();
        for (index, layer) in layers.iter().enumerate() {
            if matches!(layer.0.as_ref(), Layer::RationalFunction { .. }) {
                rational = rational.primitive(Value::zero())?;
                images[index] = rational.generator()?;
                originals.push(layer.generator()?);
            }
        }
        let mut target = rational.clone();
        let mut degree = 1usize;
        let mut algebraic = Vec::new();
        for (index, layer) in layers.iter().enumerate() {
            let Layer::Algebraic { base, defining, .. } = layer.0.as_ref() else {
                continue;
            };
            let rank = defining.len() - 1;
            degree = degree.checked_mul(rank).ok_or(FieldError::Arithmetic)?;
            if degree > MAX_EXTENSION_DEGREE {
                return Ok(None);
            }
            let prefix =
                ArithmeticMap::new(base.clone(), target.clone(), images[..index].to_vec())?;
            let defining = defining
                .iter()
                .map(|coefficient| prefix.apply(coefficient))
                .collect::<Exact<Vec<_>>>()?;
            target = target.algebraic(defining)?;
            images[index] = target.generator()?;
            originals.push(layer.generator()?);
            algebraic.push((target.clone(), rank));
        }
        let forward = ArithmeticMap::new(source.clone(), target.clone(), images)?;
        let backward = ArithmeticMap::new(target, source.clone(), originals)?;
        if !forward.mutually_inverse(&backward)? {
            return Err(FieldError::InvalidRelation);
        }
        Ok(Some(Self {
            rational,
            algebraic,
            degree,
            forward,
            backward,
        }))
    }

    fn coordinates(
        &self,
        value: &Value,
    ) -> Exact<Polynomial> {
        let mut values = vec![value.clone()];
        for (field, rank) in self.algebraic.iter().rev() {
            checkpoint()?;
            let mut lower = Vec::new();
            for current in values {
                let mut row = coordinates(&current, field);
                row.resize(*rank, Value::zero());
                lower.extend(row);
            }
            values = lower;
        }
        for value in &values {
            self.rational.check(value)?;
        }
        Ok(values)
    }
}

struct Primitive<'a> {
    chart: &'a Chart,
    theta: Value,
    defining: Polynomial,
    /// A column matrix in the original tensor chart for powers of theta.
    old_basis: Option<Vec<Polynomial>>,
}

impl<'a> Primitive<'a> {
    fn new(chart: &'a Chart) -> Exact<Option<Self>> {
        if let [(field, _)] = chart.algebraic.as_slice()
            && let Layer::Algebraic { defining, .. } = field.0.as_ref()
        {
            return Ok(Some(Self {
                chart,
                theta: field.generator()?,
                defining: defining.clone(),
                old_basis: None,
            }));
        }
        let n = chart.degree;
        let generators = chart
            .algebraic
            .iter()
            .map(|(field, _)| field.generator())
            .collect::<Exact<Vec<_>>>()?;
        // Two distinct embeddings can identify this power sum for at most
        // `generators.len()-1` integers. The finite resource ceiling may
        // stop the search before that general existence bound.
        let bound = generators
            .len()
            .saturating_sub(1)
            .saturating_mul(n)
            .saturating_mul(n.saturating_sub(1))
            / 2
            + 1;
        for shift in 1..=bound.min(MAX_SHIFTS) {
            checkpoint()?;
            let shift = Value::from_q(&Q::from_integer(shift.into()));
            let theta = generators
                .iter()
                .rev()
                .try_fold(Value::zero(), |sum, term| sum.product(&shift)?.sum(term))?;
            let mut basis = vec![Vec::with_capacity(n); n];
            let mut power = Value::one();
            for _ in 0..n {
                let coordinates = chart.coordinates(&power)?;
                for (row, value) in basis.iter_mut().zip(coordinates) {
                    row.push(value);
                }
                power = power.product(&theta)?;
            }
            let target = chart.coordinates(&power.neg())?;
            let Some([mut defining]) = solve::solve_square_columns(&mut basis.clone(), [target])
            else {
                continue;
            };
            defining.push(Value::one());
            check_polynomial(&defining)?;
            if !evaluate(&defining, &theta)?.is_zero() {
                return Err(FieldError::Arithmetic);
            }
            return Ok(Some(Self {
                chart,
                theta,
                defining,
                old_basis: Some(basis),
            }));
        }
        Ok(None)
    }

    fn coordinates(
        &self,
        value: &Value,
    ) -> Exact<Polynomial> {
        let mut coordinates = self.chart.coordinates(value)?;
        let Some(matrix) = &self.old_basis else {
            return Ok(coordinates);
        };
        let Some(mut power) =
            solve::solve_field(&mut matrix.clone(), &mut coordinates, self.chart.degree)
        else {
            return Err(FieldError::Arithmetic);
        };
        power = poly::trim(power);
        if evaluate(&power, &self.theta)? != *value {
            return Err(FieldError::Arithmetic);
        }
        Ok(power)
    }

    fn factor(
        &self,
        squarefree: &[Value],
    ) -> Exact<Option<Vec<Polynomial>>> {
        if squarefree.len() == 2 {
            return Ok(Some(vec![squarefree.to_vec()]));
        }
        let size = self
            .chart
            .degree
            .saturating_mul(squarefree.len().saturating_sub(1));
        if size > MAX_NORM_DEGREE {
            return Ok(None);
        }
        let base = &self.chart.rational;
        let z_field = base.primitive(Value::zero())?;
        let z = z_field.generator()?;
        let field = z_field.algebraic(self.defining.clone())?;
        let theta = field.generator()?;
        let coefficients = squarefree
            .iter()
            .map(|value| field.coefficients(self.coordinates(value)?))
            .collect::<Exact<Vec<_>>>()?;
        let bound = size.saturating_mul(size.saturating_sub(1)) / 2 + 1;
        for shift in 0..bound.min(MAX_SHIFTS) {
            checkpoint()?;
            let shift = Value::from_q(&Q::from_integer(shift.into()));
            let at = z.difference(&shift.product(&theta)?)?;
            let shifted = evaluate(&coefficients, &at)?;
            let norm = norm_in_power_basis(&field, &theta, &shifted, self.chart.degree)?;
            let (numerator, denominator) = fraction_coordinates(&norm, &z_field);
            if denominator != [Value::one()] || numerator.len() != size + 1 {
                return Err(FieldError::Arithmetic);
            }
            if normal::gcd(&numerator, &poly::formal_derivative(&numerator))?.len() != 1 {
                continue;
            }
            let Some(factors) = over_rational_field(base, &numerator)? else {
                continue;
            };
            let mut recovered = Vec::new();
            let substitution = vec![shift.product(&self.theta)?, Value::one()];
            for (factor, order) in factors {
                if order != 1 {
                    return Err(FieldError::Arithmetic);
                }
                let pulled = factor.iter().rev().fold(Vec::new(), |sum, coefficient| {
                    poly::add(
                        &poly::mul(&sum, &substitution),
                        std::slice::from_ref(coefficient),
                    )
                });
                check_polynomial(&pulled)?;
                let local = normal::gcd(squarefree, &pulled)?;
                if local.len() > 1 {
                    recovered.push(local);
                }
            }
            verify(
                squarefree,
                &recovered
                    .iter()
                    .cloned()
                    .map(|factor| (factor, 1))
                    .collect::<Vec<_>>(),
            )?;
            return Ok(Some(recovered));
        }
        Ok(None)
    }
}

fn evaluate(
    coefficients: &[Value],
    value: &Value,
) -> Exact<Value> {
    coefficients
        .iter()
        .rev()
        .try_fold(Value::zero(), |sum, coefficient| {
            sum.product(value)?.sum(coefficient)
        })
}

fn norm_in_power_basis(
    field: &Field,
    theta: &Value,
    value: &Value,
    rank: usize,
) -> Exact<Value> {
    let mut matrix = vec![vec![Value::zero(); rank]; rank];
    let mut column = value.clone();
    for i in 0..rank {
        checkpoint()?;
        for (j, value) in coordinates(&column, field).into_iter().enumerate() {
            matrix[j][i] = value;
        }
        column = column.product(theta)?;
    }
    let mut previous = Value::one();
    let mut sign = false;
    for index in 0..rank.saturating_sub(1) {
        let Some(row) = (index..rank).find(|&row| !matrix[row][index].is_zero()) else {
            return Ok(Value::zero());
        };
        if row != index {
            matrix.swap(row, index);
            sign = !sign;
        }
        let pivot = matrix[index][index].clone();
        for row in index + 1..rank {
            for column in index + 1..rank {
                checkpoint()?;
                matrix[row][column] = pivot
                    .product(&matrix[row][column])?
                    .difference(&matrix[row][index].product(&matrix[index][column])?)?
                    .quotient(&previous)?;
            }
        }
        previous = pivot;
    }
    let determinant = matrix
        .last()
        .and_then(|row| row.last())
        .ok_or(FieldError::Arithmetic)?;
    Ok(if sign {
        determinant.neg()
    } else {
        determinant.clone()
    })
}
