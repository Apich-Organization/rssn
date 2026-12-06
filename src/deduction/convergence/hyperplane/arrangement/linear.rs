//! Exact rational ranks, affine separation and transverse minors.

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::super::super::Rational;
use super::super::power::AffineForm;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct TransverseBasis {
    pub(super) axes: Vec<usize>,
    pub(super) determinant: Rational,
}

/// A nonzero constant combination of the active affine levels. This
/// certifies that their simultaneous small-level region is empty.
#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Separation {
    coefficients: Vec<Rational>,
    constant: Rational,
}

impl Separation {
    pub(super) fn cutoff(&self) -> Rational {
        let weight: Rational = self.coefficients.iter().map(Signed::abs).sum();
        self.constant.abs() / (Rational::from_integer(2.into()) * weight)
    }
}

pub(super) fn separation(
    forms: &[&AffineForm],
    n: usize,
) -> Option<Separation> {
    let mut system: Vec<Vec<_>> = forms
        .iter()
        .enumerate()
        .map(|(i, form)| {
            let mut row = form.coefficients.clone();
            row.push(form.offset.clone());
            row.extend((0..forms.len()).map(|j| {
                if i == j {
                    Rational::one()
                } else {
                    Rational::zero()
                }
            }));
            row
        })
        .collect();
    eliminate(&mut system, n);
    system.into_iter().find_map(|row| {
        let constant = row.get(n)?;
        (row[..n].iter().all(Zero::is_zero) && !constant.is_zero()).then(|| {
            Separation {
                coefficients: row[n + 1..].to_vec(),
                constant: constant.clone(),
            }
        })
    })
}

pub(super) fn transverse_rank(
    forms: &[&AffineForm],
    columns: &[usize],
) -> usize {
    let mut system = project(forms, columns);
    eliminate(&mut system, columns.len()).0
}

pub(super) fn best_minor(
    forms: &[&AffineForm],
    columns: &[usize],
) -> Option<TransverseBasis> {
    if forms.is_empty() || forms.len() > columns.len() {
        return None;
    }
    let mut best: Option<TransverseBasis> = None;
    for subset in 1usize..(1usize << columns.len()) {
        if usize::try_from(subset.count_ones()).ok()? != forms.len() {
            continue;
        }
        let axes: Vec<_> = columns
            .iter()
            .enumerate()
            .filter_map(|(i, &axis)| (subset & (1usize << i) != 0).then_some(axis))
            .collect();
        let mut system = project(forms, &axes);
        let (rank, determinant) = eliminate(&mut system, axes.len());
        if rank != axes.len() {
            continue;
        }
        let determinant = determinant.abs();
        if best
            .as_ref()
            .is_none_or(|old| determinant > old.determinant)
        {
            best = Some(TransverseBasis { axes, determinant });
        }
    }
    best
}

fn project(
    forms: &[&AffineForm],
    columns: &[usize],
) -> Vec<Vec<Rational>> {
    forms
        .iter()
        .map(|form| {
            columns
                .iter()
                .map(|&axis| form.coefficients[axis].clone())
                .collect()
        })
        .collect()
}

/// Forward elimination records the pivot product and row-swap parity.
/// Extra columns are transformed along with the matrix.
#[allow(
    clippy::indexing_slicing,
    reason = "the matrices are rectangular by construction"
)]
fn eliminate(
    rows: &mut [Vec<Rational>],
    columns: usize,
) -> (usize, Rational) {
    let mut rank = 0;
    let mut determinant = Rational::one();
    for column in 0..columns {
        let Some(pivot) = (rank..rows.len()).find(|&row| !rows[row][column].is_zero()) else {
            continue;
        };
        if rank != pivot {
            rows.swap(rank, pivot);
            determinant = -determinant;
        }
        let (finished, pending) = rows.split_at_mut(rank + 1);
        let selected = &finished[rank];
        let leading = &selected[column];
        determinant *= leading;
        for row in pending {
            if row[column].is_zero() {
                continue;
            }
            let scale = &row[column] / leading;
            for (slot, value) in row[column..].iter_mut().zip(&selected[column..]) {
                *slot -= &scale * value;
            }
        }
        rank += 1;
    }
    (rank, determinant)
}
