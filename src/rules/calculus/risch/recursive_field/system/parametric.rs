//! Finite sections of parametric Risch equations with a lower-field
//! multiplier. Normal finite principal parts are forced before solving
//! the joint coefficient equations. The same constant coordinates occur
//! in all polynomial, Laurent and ordinary residue conditions.

use std::collections::BTreeMap;
use std::collections::BTreeSet;

use super::super::arithmetic::fraction_coordinates;
use super::super::normal;
use super::super::poly;
use super::Exact;
use super::Field;
use super::FieldError;
use super::MAX_WIDTH;
use super::Monomial;
use super::Q;
use super::System;
use super::Value;
use super::checkpoint;
use crate::rules::calculus::risch::elem::Coeff;

struct Part {
    exact: Value,
    modes: BTreeMap<i64, Value>,
    ordinary: Value,
}

/// Returns a particular function and its joint constant parameters. An
/// unfinished or inconsistent lower system is left available to other
/// solvers. Under the monomial hypotheses, the finite section itself
/// exhausts the possible primitive polynomial or exponential modes.
pub(super) fn solve(
    field: &Field,
    base: &Field,
    kind: Monomial,
    rate: &Value,
    slope: &Value,
    rhs: &Value,
    span: &[Value],
) -> Exact<Option<Vec<Value>>> {
    if !matches!(kind, Monomial::Primitive | Monomial::Hyperexponential)
        || base.check(slope).is_err()
    {
        return Ok(None);
    }
    let parts = std::iter::once(rhs)
        .chain(span)
        .map(|rhs| decompose(field, kind, slope, rhs))
        .collect::<Exact<Vec<_>>>()?;
    let (main, parameter_parts) = parts.split_first().ok_or(FieldError::Arithmetic)?;
    let supports = parts.iter().flat_map(|part| part.modes.keys().copied());
    let modes = if kind == Monomial::Primitive {
        let upper = supports
            .max()
            .unwrap_or(-1)
            .checked_add(1)
            .ok_or(FieldError::Arithmetic)?;
        if upper > MAX_WIDTH as i64 {
            return Ok(None);
        }
        (0..=upper).collect::<Vec<_>>()
    } else {
        supports.collect::<BTreeSet<_>>().into_iter().collect()
    };
    let columns = modes.len().saturating_add(span.len());
    if columns > MAX_WIDTH || columns == 0 {
        return Ok(None);
    }
    let mut system = System::empty(columns);
    for (row, &mode) in modes.iter().enumerate() {
        checkpoint()?;
        system.rhs[row] = main.modes.get(&mode).cloned().unwrap_or_else(Value::zero);
        system.matrix[row][row] = if kind == Monomial::Hyperexponential {
            slope.sum(&rate.product(&integer(mode))?)?
        } else {
            if row + 1 < modes.len() {
                system.matrix[row][row + 1] = rate.product(&integer(mode + 1))?;
            }
            slope.clone()
        };
        for (entry, part) in system.matrix[row]
            .iter_mut()
            .skip(modes.len())
            .zip(parameter_parts)
        {
            if let Some(coefficient) = part.modes.get(&mode) {
                *entry = coefficient.neg();
            }
        }
    }
    let ordinary_columns = std::iter::repeat_n(Value::zero(), modes.len())
        .chain(parameter_parts.iter().map(|part| part.ordinary.neg()))
        .collect();
    system.project(field, None, ordinary_columns, main.ordinary.clone())?;
    let Some(values) = system.solve(base)? else {
        return Ok(None);
    };
    let (solution, parameters) = values.split_at(modes.len());
    let t = field.generator()?;
    let polynomial = solution
        .iter()
        .zip(&modes)
        .try_fold(Value::zero(), |sum, (coefficient, &mode)| {
            sum.sum(&coefficient.product(&t.power(mode)?)?)
        })?;
    let exact = parameters
        .iter()
        .zip(parameter_parts)
        .try_fold(main.exact.clone(), |sum, (parameter, part)| {
            sum.sum(&parameter.product(&part.exact)?)
        })?;
    let solution = polynomial.sum(&exact)?;
    let mut expected = rhs.clone();
    for (coefficient, value) in parameters.iter().zip(span) {
        if !coefficient.differential()?.is_zero() {
            return Err(FieldError::Arithmetic);
        }
        expected = expected.sum(&coefficient.product(value)?)?;
    }
    if solution.differential()?.sum(&slope.product(&solution)?)? != expected {
        return Err(FieldError::Arithmetic);
    }
    Ok(Some(
        std::iter::once(solution)
            .chain(parameters.iter().cloned())
            .collect(),
    ))
}

fn decompose(
    field: &Field,
    kind: Monomial,
    slope: &Value,
    rhs: &Value,
) -> Exact<Part> {
    let mut exact = Value::zero();
    let mut remainder = rhs.clone();
    if rhs.field() == Some(field)
        && let Some(local) = normal::reduce_twisted(rhs, slope)?
    {
        exact = local.exact;
        remainder = local.remainder;
    }
    let (n, d) = fraction_coordinates(&remainder, field);
    let (polynomial, proper) = poly::divrem(&n, &d).ok_or(FieldError::Arithmetic)?;
    let mut modes = BTreeMap::new();
    insert(&mut modes, 0, &polynomial)?;
    let mut ordinary = field.fraction(proper.clone(), d.clone())?;
    if kind == Monomial::Hyperexponential {
        let shift = d.iter().take_while(|value| value.is_zero()).count();
        if shift > 0 {
            let mut power = vec![Value::zero(); shift];
            power.push(Value::one());
            let numerator = normal::component(&proper, &d, &power)?;
            let shift = i64::try_from(shift).map_err(|_| FieldError::Arithmetic)?;
            insert(&mut modes, -shift, &numerator)?;
            ordinary = ordinary.difference(&field.fraction(numerator, power)?)?;
        }
    }
    Ok(Part {
        exact,
        modes,
        ordinary,
    })
}

fn insert(
    modes: &mut BTreeMap<i64, Value>,
    first: i64,
    coefficients: &[Value],
) -> Exact<()> {
    for (index, coefficient) in coefficients.iter().enumerate() {
        if coefficient.is_zero() {
            continue;
        }
        let index = i64::try_from(index).map_err(|_| FieldError::Arithmetic)?;
        let index = first.checked_add(index).ok_or(FieldError::Arithmetic)?;
        modes.insert(index, coefficient.clone());
    }
    Ok(())
}

fn integer(value: i64) -> Value {
    Value::from_q(&Q::from_integer(value.into()))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn typed_instance(kind: Monomial) {
        let x_field = Field::rationals().variable().unwrap();
        let x = x_field.generator().unwrap();
        let dx_log = x.reciprocal().unwrap();
        let (base, rate, field) = if kind == Monomial::Primitive {
            (
                x_field.clone(),
                dx_log.clone(),
                x_field.primitive(dx_log).unwrap(),
            )
        } else {
            let base = x_field.primitive(dx_log).unwrap();
            let rate = base.generator().unwrap();
            let field = base.hyperexponential(rate.clone()).unwrap();
            (base, rate, field)
        };
        let s = field.generator().unwrap();
        let p = s.sum(&Value::one()).unwrap();
        let q = s.sum(&integer(2)).unwrap();
        let slope = integer(2).product(&x).unwrap();
        let power = if kind == Monomial::Hyperexponential {
            -1
        } else {
            1
        };
        let primitive = x
            .sum(&Value::one())
            .unwrap()
            .product(&s.power(power).unwrap())
            .unwrap()
            .sum(&p.reciprocal().unwrap())
            .unwrap();
        let source = primitive
            .differential()
            .unwrap()
            .sum(&slope.product(&primitive).unwrap())
            .unwrap();
        let a = p.reciprocal().unwrap().sum(&s.power(2).unwrap()).unwrap();
        let b = q
            .reciprocal()
            .unwrap()
            .sum(&s.power(power).unwrap())
            .unwrap();
        let target = source
            .difference(&integer(2).product(&a).unwrap())
            .unwrap()
            .sum(&integer(3).product(&b).unwrap())
            .unwrap();
        let solution = solve(&field, &base, kind, &rate, &slope, &target, &[a, b])
            .unwrap()
            .unwrap();
        assert_eq!(solution, vec![primitive, integer(2), integer(-3)]);
    }

    #[test]
    fn primitive_parameters_satisfy_both_ordinary_places_and_polynomial_modes() {
        typed_instance(Monomial::Primitive);
    }

    #[test]
    fn exponential_parameters_satisfy_ordinary_places_and_two_laurent_directions() {
        typed_instance(Monomial::Hyperexponential);
    }
}
