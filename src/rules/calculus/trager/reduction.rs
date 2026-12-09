//! Bounds and exact reduction in an algebraic function field.

use std::collections::BTreeMap;

use num_rational::BigRational;
use num_traits::One;
use num_traits::Zero;

use crate::kernels::sparse_exact;
use crate::kernels::sparse_exact::Rationals;
use crate::kernels::sparse_exact::SparseMat;
use crate::rules::poly::univariate as poly;
use crate::rules::poly::univariate::QPoly;

use super::super::algebraic_field::Frac;
use super::field::Element;
use super::field::Extension;
use super::field::common_denominator;
use super::field::numerator_over;

#[derive(Debug, PartialEq, Eq)]
pub(super) enum Exactness {
    Exact(Element),
    /// There is no primitive in the declared algebra. Logarithms and
    /// primitives in individual components have not been tested.
    NotExact,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) enum Stop {
    Budget,
    Cancelled,
    Arithmetic,
}

#[derive(Clone, Copy)]
pub(super) struct Budget {
    pub columns: usize,
    pub entries: usize,
}

impl Default for Budget {
    fn default() -> Self {
        Self {
            columns: 768,
            entries: 131_072,
        }
    }
}

struct Bound {
    denominator: QPoly,
    degrees: Vec<usize>,
}

/// A finite-dimensional space containing every primitive of `f` in the
/// algebra. It includes all possible integration constants as well.
fn primitive_bound(
    extension: &Extension,
    f: &Element,
) -> Option<Bound> {
    let (numerators, denominator) = f.over_common_denominator()?;
    // At P over a finite p, with ramification e and p-adic multiplicity m
    // in the denominator, ord_P(f dx) >= -em + e - 1. A primitive with a
    // pole of order k has ord_P(du) = -k-1, so k <= e(m-1). The gcd clears
    // all its finite poles, including those over a singular affine model.
    let repeated = poly::gcd(&denominator, &poly::derivative(&denominator));
    let den_degree = denominator.len().checked_sub(1)?;
    let repeated_degree = repeated.len().checked_sub(1)?;
    let mut at_infinity = 0;
    let scale = extension.infinity_scale();
    for (index, numerator) in numerators.iter().enumerate() {
        if let Some(degree) = numerator.len().checked_sub(1) {
            let weight = degree
                .checked_add(index.checked_mul(scale)?)?
                .checked_add(1)?;
            at_infinity = at_infinity.max(weight.saturating_sub(den_degree));
        }
    }
    // If z=1/x, z^scale*Y is integral. Since ord_P(dx) = -e-1
    // at infinity, z^at_infinity*u is integral. Taking the trace of
    // repeated*u*Y^j bounds its polynomial degree as follows.
    let degrees = (0..extension.degree())
        .map(|j| {
            at_infinity
                .checked_add(j.checked_mul(scale)?)?
                .checked_add(repeated_degree)
        })
        .collect::<Option<_>>()?;
    Some(Bound {
        denominator: repeated,
        degrees,
    })
}

pub(super) fn exact_primitive(
    extension: &Extension,
    f: &Element,
    budget: Budget,
) -> Result<Exactness, Stop> {
    if f.is_zero() {
        return Ok(Exactness::Exact(Element::default()));
    }
    let Bound { denominator, degrees } = primitive_bound(extension, f).ok_or(Stop::Arithmetic)?;
    let columns = degrees
        .iter()
        .try_fold(0_usize, |n, d| n.checked_add(d.checked_add(1)?))
        .ok_or(Stop::Budget)?;
    if columns > budget.columns {
        return Err(Stop::Budget);
    }
    let scale = Frac::new(&[BigRational::one()], &denominator).ok_or(Stop::Arithmetic)?;
    let mut basis = Vec::with_capacity(degrees.len());
    let mut derivatives = Vec::with_capacity(degrees.len());
    for j in 0..degrees.len() {
        crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)?;
        let dual = extension.trace_dual(j).ok_or(Stop::Arithmetic)?;
        let element = extension.scale(&dual, &scale).ok_or(Stop::Arithmetic)?;
        derivatives.push(extension.derivative(&element).ok_or(Stop::Arithmetic)?);
        basis.push(element);
    }
    let common = common_denominator(
        basis
            .iter()
            .chain(&derivatives)
            .chain([f])
            .flat_map(Element::coefficients),
    )
    .ok_or(Stop::Arithmetic)?;
    let mut system = System::default();
    for (i, coefficient) in f.coefficients().iter().enumerate() {
        let numerator = numerator_over(coefficient, &common).ok_or(Stop::Arithmetic)?;
        for (k, value) in numerator
            .into_iter()
            .enumerate()
            .filter(|(_, c)| !c.is_zero())
        {
            system.rows.entry((i, k)).or_default().rhs = value;
        }
    }
    let mut column_offset = 0;
    for ((element, derivative), &degree) in basis.iter().zip(&derivatives).zip(&degrees) {
        crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)?;
        system.add_basis(
            element,
            derivative,
            &common,
            degree,
            column_offset,
            budget.entries,
        )?;
        column_offset += degree + 1;
    }
    crate::cancellation::checkpoint().map_err(|_| Stop::Cancelled)?;
    let mut field = Rationals;
    let (b, a) = system
        .rows
        .into_values()
        .map(|row| (row.rhs, row.coefficients))
        .unzip::<_, _, Vec<_>, Vec<_>>();
    let matrix = SparseMat {
        rows: a.len(),
        cols: columns,
        data: a,
    };
    let result = sparse_exact::solve(&mut field, &matrix, &b).ok_or(Stop::Arithmetic)?;
    let sparse_exact::Solution::Family { particular, .. } = result else {
        return Ok(Exactness::NotExact);
    };
    let mut answer = Element::default();
    let mut offset = 0;
    for (element, degree) in basis.iter().zip(degrees) {
        let end = offset + degree + 1;
        let polynomial = particular.get(offset..end).ok_or(Stop::Arithmetic)?;
        let active = polynomial
            .iter()
            .rposition(|c| !c.is_zero())
            .map_or(0, |i| i + 1);
        let term = extension
            .scale(element, &Frac::polynomial(&polynomial[..active]))
            .ok_or(Stop::Arithmetic)?;
        answer = extension.add(&answer, &term).ok_or(Stop::Arithmetic)?;
        offset = end;
    }
    if extension.derivative(&answer).as_ref() != Some(f) {
        return Err(Stop::Arithmetic);
    }
    Ok(Exactness::Exact(answer))
}

#[derive(Default)]
struct Row {
    rhs: BigRational,
    coefficients: Vec<(usize, BigRational)>,
}

#[derive(Default)]
struct System {
    rows: BTreeMap<(usize, usize), Row>,
    entries: usize,
}

impl System {
    fn add_basis(
        &mut self,
        element: &Element,
        derivative: &Element,
        denominator: &[BigRational],
        degree: usize,
        column_offset: usize,
        budget: usize,
    ) -> Result<(), Stop> {
        let scaled = |e: &Element| -> Result<Vec<QPoly>, Stop> {
            e.coefficients()
                .iter()
                .map(|c| numerator_over(c, denominator).ok_or(Stop::Arithmetic))
                .collect()
        };
        let e = scaled(element)?;
        let de = scaled(derivative)?;
        for power in 0..=degree {
            let column = column_offset + power;
            let exponent = BigRational::from_integer(power.into());
            for index in 0..e.len().max(de.len()) {
                // Numerator of D(x^power e), with the same denominator
                // for every column. Shift instead of multiplying fractions.
                let mut coefficients = de.get(index).cloned().unwrap_or_default();
                if power > 0 {
                    coefficients.insert(0, BigRational::zero());
                    if let Some(direct) = e.get(index) {
                        if coefficients.len() < direct.len() {
                            coefficients.resize(direct.len(), BigRational::zero());
                        }
                        for (value, coefficient) in coefficients.iter_mut().zip(direct) {
                            *value += &exponent * coefficient;
                        }
                    }
                }
                let shift = power.saturating_sub(1);
                for (offset, value) in coefficients
                    .into_iter()
                    .enumerate()
                    .filter(|(_, c)| !c.is_zero())
                {
                    if self.entries == budget {
                        return Err(Stop::Budget);
                    }
                    self.entries += 1;
                    self.rows
                        .entry((index, offset + shift))
                        .or_default()
                        .coefficients
                        .push((column, value));
                }
            }
        }
        Ok(())
    }
}
