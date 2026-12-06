//! Linear algebra over a coefficient field.
#![allow(
    // The tower arithmetic indexes coefficient vectors and shifts degrees by
    // hand; every index comes from a length that the surrounding loop just
    // checked, and a tower of two or three levels keeps the vectors short.
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::pedantic,
    clippy::nursery
)]

use super::elem::Coeff;

/// Gauss–Jordan elimination. Returns one solution with the free variables
/// set to zero, or `None` when the system is inconsistent.
pub fn solve_field<F: Coeff>(
    rows: &mut [Vec<F>],
    rhs: &mut [F],
    columns: usize,
) -> Option<Vec<F>> {
    let pivots = row_reduce(rows, rhs, columns)?;
    if rhs[pivots.len()..].iter().any(|value| !value.is_zero()) {
        return None;
    }
    let mut out = vec![F::zero(); columns];
    for (i, &c) in pivots.iter().enumerate() {
        out[c] = rhs[i].clone();
    }
    Some(out)
}


/// One nonzero kernel vector, or a full-column-rank decision.
pub(super) fn null_vector_field<F: Coeff>(
    rows: &mut [Vec<F>],
    columns: usize,
) -> Option<Option<Vec<F>>> {
    let mut rhs = vec![F::zero(); rows.len()];
    let pivots = row_reduce(rows, &mut rhs, columns)?;
    let Some(free) = (0..columns).find(|column| pivots.binary_search(column).is_err()) else {
        return Some(None);
    };
    let mut result = vec![F::zero(); columns];
    result[free] = F::one();
    for (row, column) in pivots.into_iter().enumerate() {
        result[column] = rows[row][free].neg();
    }
    Some(Some(result))
}

/// Solve an invertible square system with several right-hand sides.
/// Reducing the augmented columns together is also the full-rank check.
pub(super) fn solve_square_columns<F: Coeff, const N: usize>(
    rows: &mut [Vec<F>],
    targets: [Vec<F>; N],
) -> Option<[Vec<F>; N]> {
    let width = rows.len();
    if rows.iter().any(|row| row.len() != width)
        || targets.iter().any(|column| column.len() != width)
    {
        return None;
    }
    let mut dummy = vec![F::zero(); width];
    for (index, row) in rows.iter_mut().enumerate() {
        row.extend(targets.iter().map(|column| column[index].clone()));
    }
    if row_reduce(rows, &mut dummy, width)?.len() != width {
        return None;
    }
    Some(std::array::from_fn(|i| {
        rows.iter().map(|row| row[width + i].clone()).collect()
    }))
}

fn row_reduce<F: Coeff>(
    rows: &mut [Vec<F>],
    rhs: &mut [F],
    columns: usize,
) -> Option<Vec<usize>> {
    let m = rows.len();
    let mut pivots: Vec<usize> = Vec::new();
    let mut r = 0;
    for c in 0..columns {
        let Some(p) = (r..m).find(|&i| !rows[i][c].is_zero()) else {
            continue;
        };
        rows.swap(r, p);
        rhs.swap(r, p);
        let lead = rows[r][c].clone();
        let inv = lead.inv()?;
        for v in &mut rows[r] {
            *v = v.mul(&inv);
        }
        rhs[r] = rhs[r].mul(&inv);
        let (before, pivot_and_after) = rows.split_at_mut(r);
        let (pivot, after) = pivot_and_after.split_first_mut()?;
        let (rhs_before, rhs_pivot_and_after) = rhs.split_at_mut(r);
        let (pivot_rhs, rhs_after) = rhs_pivot_and_after.split_first_mut()?;
        for (row, value) in before
            .iter_mut()
            .chain(after)
            .zip(rhs_before.iter_mut().chain(rhs_after))
        {
            if !row[c].is_zero() {
                let factor = row[c].clone();
                for (v, pv) in row.iter_mut().skip(c).zip(pivot.iter().skip(c)) {
                    *v = v.sub(&factor.mul(pv));
                }
                *value = value.sub(&factor.mul(pivot_rhs));
            }
        }
        pivots.push(c);
        r += 1;
        if r == m {
            break;
        }
    }
    Some(pivots)
}
