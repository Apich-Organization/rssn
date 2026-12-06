//! Uniform injectivity on every measured slice of a convex chart box.

use num_traits::One;
use num_traits::Signed;
use num_traits::Zero;

use super::super::polynomial::Interval;
use super::super::polynomial::slope_interval;
use super::AnalyticExpr;
use super::Part;
use super::Rational;
use super::center;
use super::point;
use super::q;

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Jacobian {
    pub(super) axes: Vec<usize>,
    contraction: Rational,
    pub(super) determinant_lower: Rational,
}

/// Test the normalized derivative against the identity. With the same
/// fixed complementary coordinates, the mean value integral proves
/// injectivity for every pair in the slice. Every eigenvalue of the
/// derivative perturbation has modulus at most `contraction`, so the
/// product of the shifted eigenvalues bounds the absolute determinant.
pub(super) fn select(
    levels: &[&AnalyticExpr],
    parts: &[Part],
    leb: &[usize],
) -> Option<Jacobian> {
    if !(1..=leb.len()).contains(&levels.len()) {
        return None;
    }
    let midpoint = parts
        .iter()
        .map(|part| Some(point(center(part)?)))
        .collect::<Option<Vec<_>>>()?;
    let rank = levels.len();
    for mask in 1usize..(1usize << leb.len()) {
        if usize::try_from(mask.count_ones()).ok()? != rank {
            continue;
        }
        let axes: Vec<_> = leb
            .iter()
            .enumerate()
            .filter_map(|(i, &axis)| (mask & (1usize << i) != 0).then_some(axis))
            .collect();
        let initial = derivative(levels, &midpoint, &axes)?;
        let initial = initial
            .into_iter()
            .map(|row| row.into_iter().map(|entry| entry.lower).collect())
            .collect();
        let Some((inverse, determinant)) = inverse(initial) else {
            continue;
        };
        let jacobian = derivative(levels, parts, &axes)?;
        let contraction = error_norm(&inverse, &jacobian);
        if contraction < Rational::one() {
            let rank = i32::try_from(rank).ok()?;
            let determinant_lower = determinant.abs() * (Rational::one() - &contraction).pow(rank);
            return Some(Jacobian {
                axes,
                contraction,
                determinant_lower,
            });
        }
    }
    None
}

fn derivative(
    levels: &[&AnalyticExpr],
    parts: &[Part],
    columns: &[usize],
) -> Option<Vec<Vec<Interval>>> {
    levels
        .iter()
        .map(|level| {
            columns
                .iter()
                .map(|&axis| slope_interval(level, parts, axis))
                .collect()
        })
        .collect()
}

fn error_norm(
    inverse: &[Vec<Rational>],
    jacobian: &[Vec<Interval>],
) -> Rational {
    let rank = inverse.len();
    (0..rank)
        .map(|i| {
            (0..rank)
                .map(|j| {
                    let offset = Interval::point(if i == j {
                        -Rational::one()
                    } else {
                        Rational::zero()
                    });
                    inverse[i]
                        .iter()
                        .zip(jacobian)
                        .fold(offset, |sum, (coefficient, row)| {
                            sum.add(row[j].multiply(&Interval::point(coefficient.clone())))
                        })
                        .magnitude_upper()
                })
                .sum::<Rational>()
        })
        .max()
        .unwrap_or_else(Rational::zero)
}

/// Exact square Gauss-Jordan elimination. The inverse is used only as a
/// preconditioner, and the original determinant is tracked by row pivots.
fn inverse(mut matrix: Vec<Vec<Rational>>) -> Option<(Vec<Vec<Rational>>, Rational)> {
    let n = matrix.len();
    for (i, row) in matrix.iter_mut().enumerate() {
        row.extend((0..n).map(|j| q(i32::from(i == j))));
    }
    let mut determinant = Rational::one();
    for column in 0..n {
        let pivot = (column..n).find(|&r| !matrix[r][column].is_zero())?;
        if pivot != column {
            matrix.swap(pivot, column);
            determinant = -determinant;
        }
        let pivot_value = matrix[column][column].clone();
        determinant *= &pivot_value;
        for entry in &mut matrix[column] {
            *entry /= &pivot_value;
        }
        let active = matrix[column].clone();
        for (i, row) in matrix.iter_mut().enumerate() {
            if i == column || row[column].is_zero() {
                continue;
            }
            let coefficient = row[column].clone();
            for (slot, value) in row.iter_mut().zip(&active) {
                *slot -= &coefficient * value;
            }
        }
    }
    let inverse = matrix
        .into_iter()
        .map(|row| row.into_iter().skip(n).collect())
        .collect();
    Some((inverse, determinant))
}
