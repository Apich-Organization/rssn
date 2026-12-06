//! Rational coordinates for residues in a fixed exact power basis.

#![allow(
    clippy::arithmetic_side_effects,
    clippy::indexing_slicing,
    reason = "the indices are bounded by checked rectangular rational matrices"
)]

use num_traits::One;
use num_traits::Zero;

use crate::kernels::sparse_exact::Rationals;
use crate::kernels::sparse_exact::SparseMat;
use crate::kernels::sparse_exact::{
    self,
};

use super::super::super::coefficients::Coefficients;
use super::LocalBudget;
use super::Number;
use super::NumberField;
use super::Q;
use super::QPoly;
use super::Stop;
use super::checkpoint;

pub(super) fn degree(
    field: &NumberField,
    budget: LocalBudget,
) -> Result<usize, Stop> {
    let dimension = field.generator().len() - 1;
    if dimension > budget.residue_degree {
        return Err(Stop::Budget);
    }
    Ok(dimension)
}

/// Returns independent column indices, sorted in their input order.
pub(super) fn independent(
    values: &[Number],
    dimension: usize,
    budget: LocalBudget,
) -> Result<Vec<usize>, Stop> {
    let matrix = matrix(values, &[], dimension, budget)?;
    let result = sparse_exact::echelon(&mut Rationals, &matrix, matrix.cols, false);
    checkpoint()?;
    let mut pivot_columns: Vec<_> = result.pivots.iter().map(|&(_, c)| c).collect();
    pivot_columns.sort_unstable();
    Ok(pivot_columns)
}

/// Finds an exact coordinate vector per target. The basis must be
/// independent, and all targets must belong to its span.
pub(super) fn coordinates(
    basis: &[Number],
    values: &[Number],
    dimension: usize,
    budget: LocalBudget,
) -> Result<Option<Vec<Vec<Q>>>, Stop> {
    let matrix = matrix(basis, values, dimension, budget)?;
    let result = sparse_exact::echelon(&mut Rationals, &matrix, basis.len(), false);
    checkpoint()?;
    if result.rank() != basis.len() || result.rest.iter().any(|(_, row)| !row.is_empty()) {
        return Ok(None);
    }
    let mut coordinates = Vec::with_capacity(values.len());
    for index in 0..values.len() {
        checkpoint()?;
        let rhs_column = basis.len() + index;
        let mut solution = vec![Q::zero(); basis.len()];
        for (start, &(_, pivot)) in result.pivots.iter().enumerate().rev() {
            let row = &result.rows[start];
            let target = row
                .binary_search_by_key(&rhs_column, |(column, _)| *column)
                .ok()
                .map_or_else(Q::zero, |i| row[i].1.clone());
            let mut coefficient = None;
            let mut rhs = target;
            for (column, c) in row.iter().take_while(|(column, _)| *column < basis.len()) {
                if *column == pivot {
                    coefficient = Some(c);
                } else {
                    rhs -= c * &solution[*column];
                }
            }
            solution[pivot] = rhs
                / coefficient
                    .filter(|c| !c.is_zero())
                    .ok_or(Stop::Arithmetic)?;
        }
        coordinates.push(solution);
    }
    Ok(Some(coordinates))
}

pub(super) fn minimal_polynomial(
    field: &NumberField,
    residue: &Number,
    budget: LocalBudget,
) -> Result<QPoly, Stop> {
    let dimension = degree(field, budget)?;
    if !field.admits(residue) {
        return Err(Stop::Arithmetic);
    }
    if residue.coordinates().len() <= 1 {
        let value = residue
            .coordinates()
            .first()
            .cloned()
            .unwrap_or_else(Q::zero);
        return Ok(vec![-value, Q::one()]);
    }
    let mut powers = vec![field.embed(Q::one())];
    let mut value = residue.clone();
    for _ in 1..=dimension {
        checkpoint()?;
        if let Some(mut found) =
            coordinates(&powers, std::slice::from_ref(&value), dimension, budget)?
        {
            let relation = found.pop().ok_or(Stop::Arithmetic)?;
            let mut polynomial: Vec<_> = relation.into_iter().map(|q| -q).collect();
            polynomial.push(Q::one());
            return Ok(polynomial);
        }
        powers.push(value.clone());
        value = field.mul(&value, residue);
    }
    Err(Stop::Arithmetic)
}

fn matrix(
    first: &[Number],
    second: &[Number],
    dimension: usize,
    budget: LocalBudget,
) -> Result<SparseMat<Q>, Stop> {
    checkpoint()?;
    let columns = first.len().checked_add(second.len()).ok_or(Stop::Budget)?;
    if dimension.checked_mul(columns).ok_or(Stop::Budget)? > budget.matrix_entries {
        return Err(Stop::Budget);
    }
    let mut rows = vec![Vec::new(); dimension];
    for (column, value) in first.iter().chain(second).enumerate() {
        if value.coordinates().len() > dimension {
            return Err(Stop::Arithmetic);
        }
        for (row, coordinate) in value
            .coordinates()
            .iter()
            .enumerate()
            .filter(|(_, q)| !q.is_zero())
        {
            rows[row].push((column, coordinate.clone()));
        }
    }
    Ok(SparseMat {
        rows: dimension,
        cols: columns,
        data: rows,
    })
}
