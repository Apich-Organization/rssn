//! Recursive transport of differential systems. Algebraic extensions use
//! their exact multiplication and differential connection, and rational
//! layers transport an explicit finite section and all its residual rows.
//! A finite-section failure is inconclusive unless a caller separately
//! proves that the section contains all possible solutions.

mod parametric;

use super::Exact;
use super::Field;
use super::FieldError;
use super::Layer;
use super::Monomial;
use super::Polynomial;
use super::Q;
use super::Value;
use super::arithmetic::coordinates;
use super::arithmetic::fraction_coordinates;
use super::check_polynomial;
use super::checkpoint;
use super::mapping::DifferentialMap;
use super::poly;
use crate::rules::calculus::algebraic_field::Frac;
use crate::rules::calculus::risch::elem::Coeff;
use crate::rules::calculus::risch::linear_rde;
use crate::rules::calculus::risch::solve;

const MAX_WIDTH: usize = 48;
const MAX_DEGREE: usize = 96;
const MAX_CONSTRAINTS: usize = 256;

struct Constraint {
    coefficients: Vec<Value>,
    rhs: Value,
}

/// Equations are `D yi + Aij*yj = bi`, with simultaneous algebraic rows.
pub(super) struct System {
    matrix: Vec<Vec<Value>>,
    rhs: Vec<Value>,
    constraints: Vec<Constraint>,
}

type RationalSystem = (Vec<Vec<Frac>>, Vec<Frac>, Vec<linear_rde::Constraint>);

/// Inner connection transformations preserve the entire solution space.
#[derive(Clone, Debug)]
pub(super) enum ConnectionInconsistency {
    Component(Vec<usize>, Box<Self>),
    NumberConstants(Box<Self>),
    Algebraic(Box<Self>),
    Rational(linear_rde::SystemInconsistency),
}

pub(super) fn primitive_polynomial_system(
    base: &Field,
    rate: &Value,
    coefficients: &[Value],
) -> Exact<System> {
    let order = coefficients.len();
    if !(2..=MAX_WIDTH).contains(&order) {
        return Err(FieldError::Arithmetic);
    }
    base.check(rate)?;
    let mut system = System::empty(order);
    for (index, row) in system.matrix.iter_mut().enumerate().take(order - 1) {
        row[index + 1] = rate.product(&Value::from_q(&Q::from_integer((index + 2).into())))?;
    }
    system.rhs[..order - 1].clone_from_slice(&coefficients[1..]);
    Ok(system)
}

pub(super) fn scalar_system(
    field: &Field,
    slope: &Value,
    rhs: &Value,
) -> Exact<System> {
    field.check(slope)?;
    field.check(rhs)?;
    Ok(System {
        matrix: vec![vec![slope.clone()]],
        rhs: vec![rhs.clone()],
        constraints: Vec::new(),
    })
}

pub(super) fn integrate(
    source: &Value,
    variable: &Field,
) -> Exact<Option<Value>> {
    Ok(solve_span(
        source.field().unwrap_or(variable),
        &Value::zero(),
        source,
        &[],
    )?
    .and_then(|mut values| values.pop()))
}

/// Solves the Coupled Real RDE:
/// `D(u) + a*u - eta_prime*v = f`, `D(v) + a*v + eta_prime*u = g`
/// over an arbitrary recursive/algebraic base field.
pub(super) fn solve_coupled(
    base: &Field,
    a: &Value,
    eta_prime: &Value,
    f: &Value,
    g: &Value,
) -> Exact<Option<(Value, Value)>> {
    base.check(a)?;
    base.check(eta_prime)?;
    base.check(f)?;
    base.check(g)?;
    let system = System {
        matrix: vec![
            vec![a.clone(), eta_prime.neg()],
            vec![eta_prime.clone(), a.clone()],
        ],
        rhs: vec![f.clone(), g.clone()],
        constraints: Vec::new(),
    };
    let Some(mut sol) = system.solve(base)? else {
        return Ok(None);
    };
    if sol.len() != 2 {
        return Ok(None);
    }
    let v = sol.pop().ok_or(FieldError::Arithmetic)?;
    let u = sol.pop().ok_or(FieldError::Arithmetic)?;
    Ok(Some((u, v)))
}

/// Coordinates after the first have derivative zero. They preserve joint
/// freedom and are solved with the primitive, including at the base field.
/// The result contains `y, c1, c2, ...` for `Dy + slope*y = rhs + Σ ci*span[i]`.
pub(super) fn solve_span(
    field: &Field,
    slope: &Value,
    rhs: &Value,
    span: &[Value],
) -> Exact<Option<Vec<Value>>> {
    field.check(slope)?;
    field.check(rhs)?;
    if !span.is_empty()
        && let Layer::RationalFunction { base, kind, rate, .. } = field.0.as_ref()
        && let Ok(Some(solution)) = parametric::solve(field, base, *kind, rate, slope, rhs, span)
    {
        return Ok(Some(solution));
    }
    if span.is_empty()
        && let Layer::RationalFunction { base, kind, rate, .. } = field.0.as_ref()
        && !matches!(kind, Monomial::Variable)
        && base.check(slope).is_ok()
    {
        if let Some(cache) = field.cache()
            && let Ok(guard) = cache.lock()
            && let Some(cached) = guard.get_sub_rde(field, slope, rhs)?
        {
            return Ok(cached.map(|v| vec![v]));
        }
        let solved = solve_monomial(field, base, *kind, rate, slope, rhs);
        if let Ok(sol) = &solved
            && let Some(cache) = field.cache()
            && let Ok(mut guard) = cache.lock()
        {
            let _ = guard.insert_sub_rde(field, slope.clone(), rhs.clone(), sol.clone());
        }
        if let Ok(Some(value)) = solved {
            return Ok(Some(vec![value]));
        }
    }
    if span.is_empty()
        && let Layer::Algebraic { base, defining, .. } = field.0.as_ref()
        && base.check(slope).is_ok()
        && let Ok(Some(value)) = super::relative_kummer::solve(field, base, defining, slope, rhs)
    {
        return Ok(Some(vec![value]));
    }
    if span.is_empty()
        && matches!(field.0.as_ref(), Layer::RationalFunction { kind, .. } if *kind != Monomial::Variable)
        && slope.field() == Some(field)
        && let Ok(Some(local)) = super::polar_rde::reduce_simple_multiplier(field, slope, rhs)
    {
        let mut tail = System::empty(1);
        tail.rhs[0] = local.remainder;
        tail.matrix[0][0] = slope.clone();
        if let Some(remainder) = tail.solve(field)?.and_then(|mut values| values.pop()) {
            let value = local.exact.sum(&remainder)?;
            if value.differential()?.sum(&slope.product(&value)?)? != *rhs {
                return Err(FieldError::Arithmetic);
            }
            return Ok(Some(vec![value]));
        }
    }
    let mut system = System::empty(span.len() + 1);
    system.rhs[0] = rhs.clone();
    system.matrix[0][0] = slope.clone();
    for (column, weight) in system.matrix[0].iter_mut().skip(1).zip(span) {
        field.check(weight)?;
        *column = weight.neg();
    }
    system.solve(field)
}

fn solve_monomial(
    field: &Field,
    base: &Field,
    kind: Monomial,
    rate: &Value,
    slope: &Value,
    rhs: &Value,
) -> Exact<Option<Value>> {
    let mut exact = Value::zero();
    let mut remaining = rhs.clone();
    if rhs.field() == Some(field)
        && let Some(local) = super::normal::reduce_twisted(rhs, slope)?
    {
        if local
            .poles
            .iter()
            .any(|pole| !poly::is_zero(&pole.numerator))
        {
            return Ok(None);
        }
        exact = local.exact;
        remaining = local.remainder;
    }
    if remaining.is_zero() {
        return Ok(Some(exact));
    }
    if kind == Monomial::Hyperexponential {
        let (numerator, denominator) = fraction_coordinates(&remaining, field);
        let shift = denominator.len().saturating_sub(1);
        if !denominator[..shift].iter().all(Coeff::is_zero) {
            return Ok(None);
        }
        let mut coefficients = Vec::new();
        for (index, coefficient) in numerator.iter().enumerate() {
            checkpoint()?;
            let power =
                Q::from_integer(num_bigint::BigInt::from(index) - num_bigint::BigInt::from(shift));
            let diagonal = slope.sum(&rate.product(&Value::from_q(&power))?)?;
            let Some(solution) =
                solve_span(base, &diagonal, coefficient, &[])?.and_then(|mut values| values.pop())
            else {
                return Ok(None);
            };
            coefficients.push(solution);
        }
        let value = exact.sum(&field.fraction(coefficients, denominator)?)?;
        if value.differential()?.sum(&slope.product(&value)?)? != *rhs {
            return Err(FieldError::Arithmetic);
        }
        return Ok(Some(value));
    }
    // Polynomial primitive coordinates retain their free constants in
    // one system, so a lower-order equation can determine them later.
    if kind == Monomial::Primitive && !exact.is_zero() {
        let mut system = System::empty(1);
        system.rhs[0] = remaining;
        system.matrix[0][0] = slope.clone();
        if let Some(tail) = system.solve(field)?.and_then(|mut values| values.pop()) {
            let value = exact.sum(&tail)?;
            if value.differential()?.sum(&slope.product(&value)?)? != *rhs {
                return Err(FieldError::Arithmetic);
            }
            return Ok(Some(value));
        }
    }
    Ok(None)
}

impl System {
    fn solve(
        &self,
        field: &Field,
    ) -> Exact<Option<Vec<Value>>> {
        checkpoint()?;
        if self.rhs.iter().all(Coeff::is_zero)
            && self.constraints.iter().all(|row| row.rhs.is_zero())
        {
            return Ok(Some(vec![Value::zero(); self.rhs.len()]));
        }
        if self
            .constraints
            .iter()
            .any(|row| !row.rhs.is_zero() && row.coefficients.iter().all(Coeff::is_zero))
        {
            return Ok(None);
        }
        if let Some(components) = self.components() {
            let mut answer = vec![Value::zero(); self.rhs.len()];
            for indices in components {
                let Some(values) = self.subsystem(&indices).solve(field)? else {
                    return Ok(None);
                };
                for (index, value) in indices.into_iter().zip(values) {
                    answer[index] = value;
                }
            }
            self.check(&answer)?;
            return Ok(Some(answer));
        }
        let values = match field.0.as_ref() {
            | Layer::Rationals => self.solve_rational_constants()?,
            | Layer::RationalFunction {
                base,
                kind: Monomial::Variable,
                ..
            } if matches!(base.0.as_ref(), Layer::Rationals) => self.solve_rational(field)?,
            | Layer::RationalFunction {
                base,
                kind: Monomial::Variable,
                ..
            } if matches!(
                base.0.as_ref(),
                Layer::Algebraic {
                    number_field: true,
                    ..
                }
            ) =>
            {
                self.solve_over_number_constants(field, base)?
            },
            | Layer::Algebraic { base, defining, .. } => {
                self.solve_algebraic(field, base, defining.len() - 1)?
            },
            | Layer::RationalFunction { base, kind, .. } => {
                self.solve_section(field, base, *kind)?
            },
        };
        if let Some(values) = &values {
            self.check(values)?;
        }
        Ok(values)
    }

    pub(super) fn prove_inconsistency(
        &self,
        field: &Field,
    ) -> Exact<Option<ConnectionInconsistency>> {
        use ConnectionInconsistency as Witness;
        checkpoint()?;
        if let Some(components) = self.components() {
            for indices in components {
                if let Some(proof) = self.subsystem(&indices).prove_inconsistency(field)? {
                    return Ok(Some(Witness::Component(indices, Box::new(proof))));
                }
            }
            return Ok(None);
        }
        match field.0.as_ref() {
            | Layer::RationalFunction {
                base,
                kind: Monomial::Variable,
                ..
            } if matches!(base.0.as_ref(), Layer::Rationals) => {
                let (matrix, rhs, constraints) = self.rational_coefficients(field)?;
                Ok(
                    linear_rde::SystemInconsistency::prove(&matrix, &rhs, &constraints)
                        .ok()
                        .flatten()
                        .map(Witness::Rational),
                )
            },
            | Layer::RationalFunction {
                base,
                kind: Monomial::Variable,
                ..
            } if matches!(
                base.0.as_ref(),
                Layer::Algebraic {
                    number_field: true,
                    ..
                }
            ) =>
            {
                let (target, forward, _) = rational_constant_chart(field, base)?;
                Ok(self
                    .transport(&forward)?
                    .prove_inconsistency(&target)?
                    .map(|w| Witness::NumberConstants(Box::new(w))))
            },
            | Layer::Algebraic { base, defining, .. } => {
                let Some(lower) = self.lower_algebraic(field, defining.len() - 1)? else {
                    return Ok(None);
                };
                Ok(lower
                    .prove_inconsistency(base)?
                    .map(|w| Witness::Algebraic(Box::new(w))))
            },
            | _ => Ok(None),
        }
    }

    pub(super) fn check_inconsistency(
        &self,
        field: &Field,
        proof: &ConnectionInconsistency,
    ) -> Exact<bool> {
        use ConnectionInconsistency as Witness;
        checkpoint()?;
        match (proof, field.0.as_ref()) {
            | (Witness::Component(indices, proof), _) => {
                if !self
                    .components()
                    .is_some_and(|components| components.contains(indices))
                {
                    return Ok(false);
                }
                self.subsystem(indices).check_inconsistency(field, proof)
            },
            | (
                Witness::Rational(proof),
                Layer::RationalFunction {
                    base,
                    kind: Monomial::Variable,
                    ..
                },
            ) if matches!(base.0.as_ref(), Layer::Rationals) => {
                let (matrix, rhs, constraints) = self.rational_coefficients(field)?;
                Ok(proof.check(&matrix, &rhs, &constraints) == Ok(true))
            },
            | (
                Witness::NumberConstants(proof),
                Layer::RationalFunction {
                    base,
                    kind: Monomial::Variable,
                    ..
                },
            ) if matches!(
                base.0.as_ref(),
                Layer::Algebraic {
                    number_field: true,
                    ..
                }
            ) =>
            {
                let (target, forward, _) = rational_constant_chart(field, base)?;
                self.transport(&forward)?
                    .check_inconsistency(&target, proof)
            },
            | (Witness::Algebraic(proof), Layer::Algebraic { base, defining, .. }) => {
                let Some(lower) = self.lower_algebraic(field, defining.len() - 1)? else {
                    return Ok(false);
                };
                lower.check_inconsistency(base, proof)
            },
            | _ => Ok(false),
        }
    }

    fn components(&self) -> Option<Vec<Vec<usize>>> {
        let width = self.rhs.len();
        let mut groups = (0..width).collect::<Vec<_>>();
        let mut union = |i: usize, j: usize| {
            let first = groups[i];
            let second = groups[j];
            if first != second {
                for group in &mut groups {
                    if *group == second {
                        *group = first;
                    }
                }
            }
        };
        for (i, row) in self.matrix.iter().enumerate() {
            for (j, weight) in row.iter().enumerate() {
                if !weight.is_zero() {
                    union(i, j);
                }
            }
        }
        for row in &self.constraints {
            let mut support = row
                .coefficients
                .iter()
                .enumerate()
                .filter(|(_, c)| !c.is_zero());
            if let Some((first, _)) = support.next() {
                for (index, _) in support {
                    union(first, index);
                }
            }
        }
        let mut parts = vec![Vec::new(); width];
        for (index, group) in groups.into_iter().enumerate() {
            parts[group].push(index);
        }
        parts.retain(|component| !component.is_empty());
        (parts.len() > 1).then_some(parts)
    }

    fn subsystem(
        &self,
        indices: &[usize],
    ) -> Self {
        let select = |row: &[Value]| indices.iter().map(|&i| row[i].clone()).collect::<Vec<_>>();
        Self {
            matrix: indices.iter().map(|&i| select(&self.matrix[i])).collect(),
            rhs: select(&self.rhs),
            constraints: self
                .constraints
                .iter()
                .filter_map(|row| {
                    let coefficients = select(&row.coefficients);
                    if coefficients.iter().all(Coeff::is_zero) {
                        None
                    } else {
                        Some(Constraint {
                            coefficients,
                            rhs: row.rhs.clone(),
                        })
                    }
                })
                .collect(),
        }
    }

    /// C(x) and Q(x)[alpha] have the same differential structure when
    /// alpha is an admitted algebraic constant. Moving its coordinate
    /// basis above x reaches the certified rational system backend.
    fn solve_over_number_constants(
        &self,
        field: &Field,
        constants: &Field,
    ) -> Exact<Option<Vec<Value>>> {
        let (target, forward, backward) = rational_constant_chart(field, constants)?;
        let system = self.transport(&forward)?;
        system
            .solve(&target)?
            .map(|values| values.iter().map(|value| backward.apply(value)).collect())
            .transpose()
    }

    fn transport(
        &self,
        map: &DifferentialMap,
    ) -> Exact<Self> {
        let row = |values: &[Value]| {
            values
                .iter()
                .map(|value| map.apply(value))
                .collect::<Exact<Vec<_>>>()
        };
        let matrix = self
            .matrix
            .iter()
            .map(|values| row(values))
            .collect::<Exact<Vec<_>>>()?;
        let rhs = row(&self.rhs)?;
        let constraints = self
            .constraints
            .iter()
            .map(|constraint| {
                Ok(Constraint {
                    coefficients: row(&constraint.coefficients)?,
                    rhs: map.apply(&constraint.rhs)?,
                })
            })
            .collect::<Exact<Vec<_>>>()?;
        Ok(Self {
            matrix,
            rhs,
            constraints,
        })
    }

    fn solve_rational_constants(&self) -> Exact<Option<Vec<Value>>> {
        let mut matrix = self.matrix.clone();
        let mut rhs = self.rhs.clone();
        for row in &self.constraints {
            matrix.push(row.coefficients.clone());
            rhs.push(row.rhs.clone());
        }
        Ok(solve::solve_field(&mut matrix, &mut rhs, self.rhs.len()))
    }

    fn rational_coefficients(
        &self,
        field: &Field,
    ) -> Exact<RationalSystem> {
        let convert = |value: &Value| {
            let (n, d) = fraction_coordinates(value, field);
            let rational = |coefficients: Polynomial| {
                coefficients
                    .iter()
                    .map(Value::as_q)
                    .collect::<Option<Vec<Q>>>()
            };
            Frac::new(&rational(n)?, &rational(d)?)
        };
        let rational = |value: &Value| convert(value).ok_or(FieldError::Arithmetic);
        let matrix = self
            .matrix
            .iter()
            .map(|row| row.iter().map(|value| rational(&value.neg())).collect())
            .collect::<Exact<Vec<Vec<Frac>>>>()?;
        let rhs = self.rhs.iter().map(rational).collect::<Exact<Vec<_>>>()?;
        let constraints = self
            .constraints
            .iter()
            .map(|row| {
                Ok(linear_rde::Constraint {
                    coefficients: row
                        .coefficients
                        .iter()
                        .map(rational)
                        .collect::<Exact<Vec<_>>>()?,
                    value: rational(&row.rhs)?,
                })
            })
            .collect::<Exact<Vec<_>>>()?;
        Ok((matrix, rhs, constraints))
    }

    fn solve_rational(
        &self,
        field: &Field,
    ) -> Exact<Option<Vec<Value>>> {
        let (matrix, rhs, constraints) = self.rational_coefficients(field)?;
        let Ok(Some(solution)) = linear_rde::solve_constrained(&matrix, &rhs, &constraints) else {
            return Ok(None);
        };
        solution
            .into_iter()
            .map(|fraction| {
                field.fraction(
                    fraction.num.iter().map(Value::from_q).collect(),
                    fraction.den.iter().map(Value::from_q).collect(),
                )
            })
            .collect::<Exact<Vec<_>>>()
            .map(Some)
    }

    fn solve_algebraic(
        &self,
        field: &Field,
        base: &Field,
        degree: usize,
    ) -> Exact<Option<Vec<Value>>> {
        let Some(lower) = self.lower_algebraic(field, degree)? else {
            return Ok(None);
        };
        lower
            .solve(base)?
            .map(|values| {
                values
                    .chunks_exact(degree)
                    .map(|row| field.coefficients(row.to_vec()))
                    .collect()
            })
            .transpose()
    }

    fn lower_algebraic(
        &self,
        field: &Field,
        degree: usize,
    ) -> Exact<Option<Self>> {
        let dimension = degree
            .checked_mul(self.rhs.len())
            .ok_or(FieldError::Arithmetic)?;
        if dimension > MAX_WIDTH || self.constraints.len().saturating_mul(degree) > MAX_CONSTRAINTS
        {
            return Ok(None);
        }
        let basis = powers(field, degree)?;
        let derivatives = basis
            .iter()
            .map(Value::differential)
            .collect::<Exact<Vec<_>>>()?;
        let coordinates = |value: &Value| {
            let mut row = coordinates(value, field);
            row.resize(degree, Value::zero());
            row
        };
        let mut lower = Self::empty(dimension);
        for (i, (rhs, row)) in self.rhs.iter().zip(&self.matrix).enumerate() {
            lower.rhs[i * degree..(i + 1) * degree].clone_from_slice(&coordinates(rhs));
            for (j, weight) in row.iter().enumerate() {
                for (k, (power, derivative)) in basis.iter().zip(&derivatives).enumerate() {
                    let mut column = weight.product(power)?;
                    if i == j {
                        column = column.sum(derivative)?;
                    }
                    for (l, value) in coordinates(&column).into_iter().enumerate() {
                        lower.matrix[i * degree + l][j * degree + k] = value;
                    }
                }
            }
        }
        for row in &self.constraints {
            let mut columns = Vec::with_capacity(dimension);
            for weight in &row.coefficients {
                for power in &basis {
                    columns.push(coordinates(&weight.product(power)?));
                }
            }
            for (index, rhs) in coordinates(&row.rhs).into_iter().enumerate() {
                lower.constraints.push(Constraint {
                    coefficients: columns.iter().map(|column| column[index].clone()).collect(),
                    rhs,
                });
            }
        }
        Ok(Some(lower))
    }

    fn solve_section(
        &self,
        field: &Field,
        base: &Field,
        kind: Monomial,
    ) -> Exact<Option<Vec<Value>>> {
        let mut denominator = vec![Value::one()];
        let mut order = 0usize;
        for value in self.inputs() {
            let (num, den) = fraction_coordinates(value, field);
            let common = poly::checked_gcd(&denominator, &den).ok_or(FieldError::Arithmetic)?;
            let addition = poly::exact_div(&den, &common).ok_or(FieldError::Arithmetic)?;
            denominator = poly::mul(&denominator, &addition);
            check_polynomial(&denominator)?;
            if denominator.len() > MAX_WIDTH {
                return Ok(None);
            }
            order = order.max(num.len().saturating_sub(den.len()));
        }
        let increment = usize::from(matches!(kind, Monomial::Primitive | Monomial::Variable));
        // Trying the polynomial section before the input-pole section is
        // useful when all poles were removed by the preceding Hermite step.
        for den in [&[Value::one()][..], denominator.as_slice()] {
            let width = den.len() + order + increment;
            let dimension = width.saturating_mul(self.rhs.len());
            if dimension > MAX_WIDTH {
                continue;
            }
            let q = field.fraction(den.to_vec(), vec![Value::one()])?;
            let logarithmic_derivative = q.differential()?.quotient(&q)?;
            let powers = powers(field, width)?;
            let derivatives = powers
                .iter()
                .map(Value::differential)
                .collect::<Exact<Vec<_>>>()?;
            let mut lower = Self::empty(dimension);
            for (i, (rhs, row)) in self.rhs.iter().zip(&self.matrix).enumerate() {
                let mut columns = Vec::with_capacity(dimension);
                for (j, weight) in row.iter().enumerate() {
                    let adjusted = if i == j {
                        weight.difference(&logarithmic_derivative)?
                    } else {
                        weight.clone()
                    };
                    for (power, derivative) in powers.iter().zip(&derivatives) {
                        let mut value = adjusted.product(power)?;
                        if i == j {
                            value = value.sum(derivative)?;
                        }
                        columns.push(value);
                    }
                }
                lower.project(
                    field,
                    Some(i * width..(i + 1) * width),
                    columns,
                    rhs.product(&q)?,
                )?;
            }
            for row in &self.constraints {
                let mut columns = Vec::with_capacity(dimension);
                for weight in &row.coefficients {
                    for power in &powers {
                        columns.push(weight.product(power)?);
                    }
                }
                lower.project(field, None, columns, row.rhs.product(&q)?)?;
            }
            if let Some(solution) = lower.solve(base)? {
                let values = solution
                    .chunks_exact(width)
                    .map(|row| field.fraction(row.to_vec(), den.to_vec()))
                    .collect::<Exact<Vec<_>>>()?;
                return Ok(Some(values));
            }
            if denominator.len() == 1 {
                break;
            }
        }
        Ok(None)
    }

    fn project(
        &mut self,
        field: &Field,
        differentiated: Option<std::ops::Range<usize>>,
        columns: Vec<Value>,
        rhs: Value,
    ) -> Exact<()> {
        let mut denominator = vec![Value::one()];
        let parts = std::iter::once(rhs)
            .chain(columns)
            .map(|value| fraction_coordinates(&value, field))
            .collect::<Vec<_>>();
        let mut polys = Vec::with_capacity(parts.len());
        for (num, den) in parts {
            // Polynomial projection leaves the derivative coordinates in
            // echelon form. Proper fractions yield additional exact rows.
            let (polynomial, numerator) = poly::divrem(&num, &den).ok_or(FieldError::Arithmetic)?;
            let common = poly::checked_gcd(&denominator, &den).ok_or(FieldError::Arithmetic)?;
            denominator = poly::mul(
                &denominator,
                &poly::exact_div(&den, &common).ok_or(FieldError::Arithmetic)?,
            );
            check_polynomial(&denominator)?;
            if denominator.len().max(polynomial.len()) > MAX_DEGREE {
                return Err(FieldError::Arithmetic);
            }
            polys.push((polynomial, numerator, den));
        }
        let target = polys.first().ok_or(FieldError::Arithmetic)?;
        let polynomial_rows = polys
            .iter()
            .map(|(value, _, _)| value.len())
            .max()
            .unwrap_or(0);
        let width = differentiated.as_ref().map_or(0, std::ops::Range::len);
        for row in 0..polynomial_rows.max(width) {
            let rhs = at(&target.0, row);
            let coefficients = polys
                .iter()
                .skip(1)
                .map(|(poly, _, _)| at(poly, row))
                .collect();
            if let Some(derivative) = differentiated
                .as_ref()
                .and_then(|range| range.clone().nth(row))
            {
                self.rhs[derivative] = rhs;
                self.matrix[derivative] = coefficients;
            } else {
                self.add_constraint(coefficients, rhs)?;
            }
        }
        let proper = polys
            .iter()
            .map(|(_, numerator, den)| {
                let scale = poly::exact_div(&denominator, den).ok_or(FieldError::Arithmetic)?;
                let numerator = poly::mul(numerator, &scale);
                check_polynomial(&numerator)?;
                Ok(numerator)
            })
            .collect::<Exact<Vec<_>>>()?;
        for row in 0..proper.iter().map(Vec::len).max().unwrap_or(0) {
            let rhs = at(&proper[0], row);
            let coefficients = proper.iter().skip(1).map(|poly| at(poly, row)).collect();
            self.add_constraint(coefficients, rhs)?;
        }
        Ok(())
    }

    fn empty(dimension: usize) -> Self {
        Self {
            matrix: vec![vec![Value::zero(); dimension]; dimension],
            rhs: vec![Value::zero(); dimension],
            constraints: Vec::new(),
        }
    }

    fn add_constraint(
        &mut self,
        coefficients: Vec<Value>,
        rhs: Value,
    ) -> Exact<()> {
        if rhs.is_zero() && coefficients.iter().all(Coeff::is_zero) {
            return Ok(());
        }
        if self.constraints.len() >= MAX_CONSTRAINTS {
            return Err(FieldError::Arithmetic);
        }
        self.constraints.push(Constraint { coefficients, rhs });
        Ok(())
    }

    fn inputs(&self) -> impl Iterator<Item = &Value> {
        self.rhs.iter().chain(self.matrix.iter().flatten()).chain(
            self.constraints
                .iter()
                .flat_map(|row| std::iter::once(&row.rhs).chain(&row.coefficients)),
        )
    }

    fn check(
        &self,
        solution: &[Value],
    ) -> Exact<()> {
        let dot = |row: &[Value]| {
            row.iter()
                .zip(solution)
                .try_fold(Value::zero(), |sum, (weight, value)| {
                    sum.sum(&weight.product(value)?)
                })
        };
        if self.rhs.len() != solution.len() {
            return Err(FieldError::Arithmetic);
        }
        for ((rhs, row), value) in self.rhs.iter().zip(&self.matrix).zip(solution) {
            if value.differential()?.sum(&dot(row)?)? != *rhs {
                return Err(FieldError::Arithmetic);
            }
        }
        for row in &self.constraints {
            if dot(&row.coefficients)? != row.rhs {
                return Err(FieldError::Arithmetic);
            }
        }
        Ok(())
    }
}

fn rational_constant_chart(
    field: &Field,
    constants: &Field,
) -> Exact<(Field, DifferentialMap, DifferentialMap)> {
    let Layer::Algebraic {
        defining,
        number_field: true,
        ..
    } = constants.0.as_ref()
    else {
        return Err(FieldError::InvalidRelation);
    };
    let x_field = Field::rationals().variable()?;
    let target = x_field.algebraic(defining.clone())?;
    let forward = DifferentialMap::new(
        field.clone(),
        target.clone(),
        vec![target.generator()?, x_field.generator()?],
    )?;
    let backward = DifferentialMap::new(
        target.clone(),
        field.clone(),
        vec![field.generator()?, constants.generator()?],
    )?;
    if !forward.mutually_inverse(&backward)? {
        return Err(FieldError::InvalidRelation);
    }
    Ok((target, forward, backward))
}

fn powers(
    field: &Field,
    count: usize,
) -> Exact<Vec<Value>> {
    let generator = field.generator()?;
    let mut power = Value::one();
    let mut values = Vec::with_capacity(count);
    for _ in 0..count {
        values.push(power.clone());
        power = power.product(&generator)?;
    }
    Ok(values)
}

fn at(
    poly: &[Value],
    index: usize,
) -> Value {
    poly.get(index).cloned().unwrap_or_else(Value::zero)
}
