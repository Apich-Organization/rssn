//! Sparse polynomial plane charts and characteristic-zero implicit series.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked chart degrees and series dimensions"
)]

use std::collections::BTreeMap;

use num_traits::One;
use num_traits::Zero;

use super::super::coefficients::Coefficients;
use super::super::coefficients::Polynomials;
use super::super::coefficients::trim;
use super::LocalBudget;
use super::Number;
use super::NumberField;
use super::Q;
use super::Stop;
use super::checkpoint;
use super::residue::Embedding;

type Monomial = (usize, usize);

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub(super) struct Plane(BTreeMap<Monomial, Number>);

impl Plane {
    pub(super) fn monomial(
        exp: Monomial,
        coefficient: Number,
    ) -> Self {
        Self(BTreeMap::from([(exp, coefficient)]))
    }

    pub(super) fn add_term(
        &mut self,
        field: &NumberField,
        exp: Monomial,
        coefficient: Number,
        budget: LocalBudget,
    ) -> Result<(), Stop> {
        if field.is_zero(&coefficient) {
            return Ok(());
        }
        if exp.0.checked_add(exp.1).ok_or(Stop::Budget)? > budget.chart_degree {
            return Err(Stop::Budget);
        }
        if let Some(previous) = self.0.get_mut(&exp) {
            *previous = field.add(previous, &coefficient);
            if field.is_zero(previous) {
                self.0.remove(&exp);
            }
        } else {
            if self.0.len() >= budget.chart_terms {
                return Err(Stop::Budget);
            }
            self.0.insert(exp, coefficient);
        }
        Ok(())
    }

    pub(super) fn lift(
        &self,
        embedding: &Embedding,
    ) -> Self {
        Self(
            self.0
                .iter()
                .map(|(&exp, value)| (exp, embedding.lift(value)))
                .collect(),
        )
    }

    pub(super) fn translated(
        &self,
        field: &NumberField,
        first: &Number,
        second: &Number,
        budget: LocalBudget,
    ) -> Result<Self, Stop> {
        let deg_x = self.0.keys().map(|e| e.0).max().unwrap_or(0);
        let deg_y = self.0.keys().map(|e| e.1).max().unwrap_or(0);
        let px = translations(field, first, deg_x);
        let py = translations(field, second, deg_y);
        let mut result = Self::default();
        for (&(i, j), coefficient) in &self.0 {
            for (ix, x) in px[i].iter().enumerate().filter(|(_, c)| !field.is_zero(c)) {
                for (iy, y) in py[j].iter().enumerate().filter(|(_, c)| !field.is_zero(c)) {
                    result.add_term(
                        field,
                        (ix, iy),
                        field.mul(coefficient, &field.mul(x, y)),
                        budget,
                    )?;
                }
            }
        }
        Ok(result)
    }

    pub(super) fn strict_transform(
        &self,
        field: &NumberField,
        vertical: bool,
        budget: LocalBudget,
    ) -> Result<Self, Stop> {
        let multiplicity = self
            .0
            .keys()
            .map(|(i, j)| i + j)
            .min()
            .ok_or(Stop::Arithmetic)?;
        if multiplicity < 2 {
            return Err(Stop::Arithmetic);
        }
        self.blow_up(field, vertical, multiplicity, budget)
    }

    pub(super) fn total_transform(
        &self,
        field: &NumberField,
        vertical: bool,
        budget: LocalBudget,
    ) -> Result<Self, Stop> {
        self.blow_up(field, vertical, 0, budget)
    }

    fn blow_up(
        &self,
        field: &NumberField,
        vertical: bool,
        divide: usize,
        budget: LocalBudget,
    ) -> Result<Self, Stop> {
        let mut output = Self::default();
        for (&(i, j), coefficient) in &self.0 {
            let radial = i
                .checked_add(j)
                .and_then(|value| value.checked_sub(divide))
                .ok_or(Stop::Arithmetic)?;
            let angular = if vertical { i } else { j };
            output.add_term(field, (radial, angular), coefficient.clone(), budget)?;
        }
        Ok(output)
    }

    /// The polynomial in the second coordinate on the first-coordinate zero fiber.
    pub(super) fn exceptional(
        &self,
        field: &NumberField,
    ) -> Vec<Number> {
        let mut result = Vec::new();
        for (&(i, j), coefficient) in &self.0 {
            if i != 0 {
                break;
            }
            result.resize(j + 1, field.embed(Q::zero()));
            result[j].clone_from(coefficient);
        }
        result
    }

    pub(super) fn coefficient(
        &self,
        exp: Monomial,
    ) -> Option<&Number> {
        self.0.get(&exp)
    }

    pub(super) fn evaluate(
        &self,
        field: &NumberField,
        u: &[Number],
        v: &[Number],
        length: usize,
    ) -> Vec<Number> {
        let degree_u = self.0.keys().map(|exp| exp.0).max().unwrap_or(0);
        let degree_v = self.0.keys().map(|exp| exp.1).max().unwrap_or(0);
        let x = powers(field, u, degree_u, length);
        let y = powers(field, v, degree_v, length);
        let mut output = Vec::new();
        for (&(i, j), coefficient) in &self.0 {
            let term = mul_series(field, &x[i], &y[j], length);
            output.resize(output.len().max(term.len()), field.embed(Q::zero()));
            for (slot, value) in output.iter_mut().zip(term) {
                *slot = field.add(slot, &field.mul(coefficient, &value));
            }
        }
        trim(field, &mut output);
        output
    }

    fn partial(
        &self,
        field: &NumberField,
        second: bool,
    ) -> Self {
        let terms = self.0.iter().filter_map(|(&(i, j), coefficient)| {
            let (exponent, remaining) = if second {
                (j, (i, j.saturating_sub(1)))
            } else {
                (i, (i.saturating_sub(1), j))
            };
            (exponent != 0).then(|| {
                (
                    remaining,
                    field.mul(coefficient, &field.embed(Q::from_integer(exponent.into()))),
                )
            })
        });
        Self(terms.collect())
    }

    /// At a regular centered point, one coordinate is a uniformizer. The
    /// other is the unique zero-constant implicit function thereof.
    pub(super) fn regular_series(
        &self,
        field: &NumberField,
        length: usize,
    ) -> Result<[Vec<Number>; 2], Stop> {
        if self.coefficient((0, 0)).is_some_and(|c| !field.is_zero(c)) {
            return Err(Stop::Arithmetic);
        }
        let (dependent_v, derivative) = if let Some(d) = self.coefficient((0, 1)) {
            (true, d)
        } else {
            (false, self.coefficient((1, 0)).ok_or(Stop::Arithmetic)?)
        };
        if field.is_zero(derivative) {
            return Err(Stop::Arithmetic);
        }
        let partial = self.partial(field, dependent_v);
        let mut uniformizer = [field.embed(Q::zero()), field.embed(Q::one())].to_vec();
        uniformizer.truncate(length);
        let mut dependent = Vec::new();
        let mut precision = 1usize;
        while precision < length {
            checkpoint()?;
            precision = precision.saturating_mul(2).min(length);
            let (u, v) = if dependent_v {
                (&uniformizer, &dependent)
            } else {
                (&dependent, &uniformizer)
            };
            let error = self.evaluate(field, u, v, precision);
            if error.is_empty() {
                continue;
            }
            let rate = partial.evaluate(field, u, v, precision);
            let correction = divide_series(field, &error, &rate, precision)?;
            dependent.resize(precision, field.embed(Q::zero()));
            for (slot, delta) in dependent.iter_mut().zip(correction) {
                *slot = field.sub(slot, &delta);
            }
            trim(field, &mut dependent);
        }
        let result = if dependent_v {
            [uniformizer, dependent]
        } else {
            [dependent, uniformizer]
        };
        if !self
            .evaluate(field, &result[0], &result[1], length)
            .is_empty()
        {
            return Err(Stop::Arithmetic);
        }
        Ok(result)
    }
}

fn translations(
    field: &NumberField,
    shift: &Number,
    degree: usize,
) -> Vec<Vec<Number>> {
    let mut result = vec![vec![field.embed(Q::one())]];
    let poly = Polynomials(field);
    let linear = [shift.clone(), field.embed(Q::one())];
    for i in 0..degree {
        let next = poly.mul(&result[i], &linear);
        result.push(next);
    }
    result
}

fn powers(
    field: &NumberField,
    argument: &[Number],
    degree: usize,
    length: usize,
) -> Vec<Vec<Number>> {
    let mut result = vec![vec![field.embed(Q::one())]];
    for i in 0..degree {
        let next = mul_series(field, &result[i], argument, length);
        result.push(next);
    }
    result
}

pub(super) fn mul_series(
    field: &NumberField,
    a: &[Number],
    b: &[Number],
    length: usize,
) -> Vec<Number> {
    if a.is_empty() || b.is_empty() || length == 0 {
        return Vec::new();
    }
    let mut result = vec![field.embed(Q::zero()); (a.len() + b.len() - 1).min(length)];
    for (offset, x) in a
        .iter()
        .take(length)
        .enumerate()
        .filter(|(_, c)| !field.is_zero(c))
    {
        for (slot, y) in result[offset..].iter_mut().zip(b) {
            if !field.is_zero(y) {
                *slot = field.add(slot, &field.mul(x, y));
            }
        }
    }
    trim(field, &mut result);
    result
}

pub(super) fn pow_series(
    field: &NumberField,
    argument: &[Number],
    mut exponent: usize,
    length: usize,
) -> Vec<Number> {
    let mut result = vec![field.embed(Q::one())];
    let mut power = argument.to_vec();
    while exponent != 0 {
        if exponent & 1 == 1 {
            result = mul_series(field, &result, &power, length);
        }
        exponent >>= 1;
        if exponent != 0 {
            power = mul_series(field, &power, &power, length);
        }
    }
    result
}

pub(super) fn evaluate_polynomial(
    field: &NumberField,
    polynomial: &[Q],
    argument: &[Number],
    length: usize,
) -> Vec<Number> {
    let mut result = Vec::new();
    for coefficient in polynomial.iter().rev() {
        result = mul_series(field, &result, argument, length);
        if let Some(first) = result.first_mut() {
            *first = field.add(first, &field.embed(coefficient.clone()));
        } else if !coefficient.is_zero() {
            result.push(field.embed(coefficient.clone()));
        }
    }
    trim(field, &mut result);
    result
}

pub(super) fn divide_series(
    field: &NumberField,
    numerator: &[Number],
    unit: &[Number],
    length: usize,
) -> Result<Vec<Number>, Stop> {
    let inverse = field
        .inverse(unit.first().ok_or(Stop::Arithmetic)?)
        .ok_or(Stop::Arithmetic)?;
    let mut quotient = Vec::with_capacity(length);
    for index in 0..length {
        let mut remainder = numerator
            .get(index)
            .cloned()
            .unwrap_or_else(|| field.embed(Q::zero()));
        for (i, coefficient) in unit.iter().enumerate().skip(1).take(index) {
            remainder = field.sub(&remainder, &field.mul(coefficient, &quotient[index - i]));
        }
        quotient.push(field.mul(&remainder, &inverse));
    }
    Ok(quotient)
}

/// Arbitrary singular relative plane curve `P(t, y) = 0` over a coefficient
/// function field `K[t]` (where `C: Coeff` represents elements of `K`).
/// Supports local blowup coordinate charts `y = t * y_1` (or `y = p(t) * y_1`)
/// and singular-locus detection via `gcd(P, dP/dy)`.
#[allow(dead_code, reason = "retained for diagnostics, verification, or tests")]
#[derive(Clone, Debug)]
pub(in super::super::super) struct RelativePlaneCurve<C: crate::rules::calculus::risch::elem::Coeff>
{
    /// Coefficients in `y`: `coeffs[j]` is a polynomial in `K[t]`.
    pub coeffs: Vec<Vec<C>>,
}

#[allow(dead_code, reason = "retained for diagnostics, verification, or tests")]
impl<C: crate::rules::calculus::risch::elem::Coeff> RelativePlaneCurve<C> {
    pub(in super::super::super) fn new(coeffs: Vec<Vec<C>>) -> Option<Self> {
        use crate::rules::calculus::risch::poly as rpoly;
        if coeffs.len() < 2 || coeffs.last().is_some_and(|c| rpoly::is_zero(c)) {
            return None;
        }
        Some(Self { coeffs })
    }

    /// Computes one local blowup transform `y = factor(t) * y_new`, dividing out
    /// the maximal common power of `factor(t)` from all coefficients.
    pub(in super::super::super) fn blowup_y(
        &self,
        factor: &[C],
    ) -> Option<(Self, usize)> {
        use crate::rules::calculus::risch::poly as rpoly;
        if rpoly::degree(factor).is_none_or(|d| d == 0) {
            return None;
        }
        let mut scaled = Vec::with_capacity(self.coeffs.len());
        let mut factor_pow = vec![C::one()];
        for coeff in &self.coeffs {
            scaled.push(rpoly::mul(coeff, &factor_pow));
            factor_pow = rpoly::mul(&factor_pow, factor);
        }
        let mut min_val = usize::MAX;
        for coeff in &scaled {
            if rpoly::is_zero(coeff) {
                continue;
            }
            let mut val = 0usize;
            let mut cur = coeff.clone();
            while let Some(q) = rpoly::exact_div(&cur, factor) {
                val += 1;
                cur = q;
            }
            min_val = min_val.min(val);
        }
        if min_val == usize::MAX || min_val == 0 {
            return Some((Self { coeffs: scaled }, 0));
        }
        let mut reduced = Vec::with_capacity(scaled.len());
        for mut coeff in scaled {
            for _ in 0..min_val {
                coeff = rpoly::exact_div(&coeff, factor)?;
            }
            reduced.push(coeff);
        }
        Some((Self { coeffs: reduced }, min_val))
    }
}
