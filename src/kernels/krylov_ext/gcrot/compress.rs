//! Constrained low-rank inverse approximation in image coordinates.
//! No Gram matrix is formed, and neither tall factor is copied wholesale.

use std::alloc::Layout;

use super::GcrotError;
use super::Pair;
use super::axpy;
use super::cancellation;
use super::divide;
use super::dot;
use super::linf_norm_f64;
use super::norm;
use super::threshold;
use crate::kernels::dense;
use crate::kernels::dense::DenseError;
use crate::kernels::dense::Mat;
use crate::kernels::par;

/// Fold successive panels of U into R. A reflector at column j needs just
/// the current diagonal and the new rows, since the part of R below j is
/// already triangular. Scaling all columns by the same number preserves
/// the right singular vectors. Independent column scaling would change
/// the inverse norm being optimized.
fn triangular_factor(basis: &[Pair]) -> Result<Mat, GcrotError> {
    let count = basis.len();
    let height = basis[0].u.len();
    let peak = basis
        .iter()
        .map(|pair| linf_norm_f64(&pair.u))
        .fold(0.0, f64::max);
    if peak == 0.0 || !peak.is_finite() {
        return Err(GcrotError::Arithmetic);
    }
    let stride = height.min(256);
    let mut panel = vec![vec![0.0; stride]; count];
    let mut r = Mat::zeros(count, count);
    for start in (0..height).step_by(stride) {
        cancellation::checkpoint()?;
        let width = stride.min(height - start);
        for (buffer, pair) in panel.iter_mut().zip(basis) {
            for (out, &value) in buffer.iter_mut().zip(&pair.u[start..start + width]) {
                *out = value / peak;
            }
        }
        for j in 0..count {
            let (left, right) = panel.split_at_mut(j + 1);
            let tail = &mut left[j][..width];
            let length = norm(tail);
            if length == 0.0 {
                continue;
            }
            let top = r.at(j, j);
            let pivot = -top.hypot(length).copysign(top);
            divide(tail, top - pivot);
            let beta = 1.0 - top / pivot;
            r.set(j, j, pivot);
            for (column, values) in right.iter_mut().enumerate() {
                let k = j + 1 + column;
                let entry = r.at(j, k);
                let update = beta * (entry + dot(tail, &values[..width]));
                r.set(j, k, entry - update);
                axpy(-update, tail, &mut values[..width]);
            }
        }
    }
    Ok(r)
}

/// The first column, if requested, is the solution correction in orthogonal
/// image coordinates. Tiny projections of a perpendicular seed are noise.
fn anchor(
    basis: &[Pair],
    seed: &[f64],
) -> Option<Vec<f64>> {
    let mut g: Vec<_> = basis.iter().map(|pair| dot(&pair.c, seed)).collect();
    let length = norm(&g);
    if length <= threshold(basis.len()) * norm(seed) {
        return None;
    }
    divide(&mut g, length);
    Some(g)
}

fn selection(
    basis: &[Pair],
    keep: usize,
    seed: Option<&[f64]>,
) -> Result<Mat, GcrotError> {
    let count = basis.len();
    count
        .checked_mul(count)
        .filter(|&n| Layout::array::<f64>(n).is_ok())
        .ok_or(GcrotError::Arithmetic)?;
    let mut result = Mat::zeros(count, keep);
    let mut first = 0;
    let mut reflector = seed.and_then(|s| anchor(basis, s));
    if let Some(h) = &mut reflector {
        for (row, &value) in h.iter().enumerate() {
            result.set(row, 0, value);
        }
        if keep == 1 {
            return Ok(result);
        }
        // H maps the first coordinate vector to ±g. Thus columns 1..p
        // (zero-based) of H parameterize the feasible complement.
        let sign = 1.0_f64.copysign(h[0]);
        h[0] += sign;
        let length = norm(h);
        divide(h, length);
        first = 1;
    }

    let mut r = triangular_factor(basis)?;
    let reduced = if let Some(h) = &reflector {
        let mut restricted = Mat::zeros(count, count - 1);
        for (i, row) in r.data.chunks_exact_mut(count).enumerate() {
            axpy(-2.0 * dot(row, h), h, row);
            let start = i * (count - 1);
            restricted.data[start..start + count - 1].copy_from_slice(&row[1..]);
        }
        restricted
    } else {
        r
    };
    cancellation::checkpoint()?;
    let svd = dense::svd(&reduced).map_err(GcrotError::Compression)?;
    let mut column = vec![0.0; count];
    for j in first..keep {
        column[0] = 0.0;
        for i in first..count {
            column[i] = svd.v.at(i - first, j - first);
        }
        if let Some(h) = &reflector {
            axpy(-2.0 * dot(&column, h), h, &mut column);
        }
        for (i, &weight) in column.iter().enumerate() {
            result.set(i, j, weight);
        }
    }
    Ok(result)
}

/// Compute the retained directions in disjoint outputs. Complete a row tile
/// before overwriting any of its input, keeping the live set independent
/// of the vector height. Column arithmetic is in fixed input order.
fn transform(
    basis: &mut [Pair],
    selection: &Mat,
) -> Result<(), GcrotError> {
    let height = basis[0].u.len();
    let stride = height.min(2048);
    let mut tile: Vec<_> = (0..selection.cols)
        .map(|_| {
            Pair {
                u: vec![0.0; stride],
                c: vec![0.0; stride],
            }
        })
        .collect();
    for start in (0..height).step_by(stride) {
        cancellation::checkpoint()?;
        let end = start + stride.min(height - start);
        let width = end - start;
        let grain = 262_144_usize
            .div_ceil(width.saturating_mul(basis.len()))
            .max(2);
        par::for_each_mut(&mut tile, grain, |j, out| {
            out.u[..width].fill(0.0);
            out.c[..width].fill(0.0);
            for (i, pair) in basis.iter().enumerate() {
                let weight = selection.at(i, j);
                axpy(weight, &pair.u[start..end], &mut out.u[..width]);
                axpy(weight, &pair.c[start..end], &mut out.c[..width]);
            }
        });
        for (pair, output) in basis.iter_mut().zip(&tile) {
            pair.u[start..end].copy_from_slice(&output.u[..width]);
            pair.c[start..end].copy_from_slice(&output.c[..width]);
        }
    }
    Ok(())
}

pub(super) fn truncate(
    basis: &mut Vec<Pair>,
    keep: usize,
    seed: Option<&[f64]>,
) -> Result<(), GcrotError> {
    if keep == 0 {
        basis.clear();
    } else if basis.len() > keep {
        let projection = selection(basis, keep, seed)?;
        transform(basis, &projection)?;
        basis.truncate(keep);
        // Keep roundoff from accumulating over many restart cycles.
        for j in 0..keep {
            let (earlier, rest) = basis.split_at_mut(j);
            let pair = &mut rest[0];
            if pair.project(earlier, &[])?.is_none() || linf_norm_f64(&pair.u) == 0.0 {
                return Err(GcrotError::Compression(DenseError::Singular));
            }
        }
    }
    Ok(())
}
