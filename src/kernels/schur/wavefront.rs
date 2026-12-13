//! Wavefront Bartels-Stewart solver for R Y + Y S = F.
//!
//! Y[i,j] depends on Y[k,j], k>i, and Y[i,l], l<j. Numbering row
//! tiles from the bottom and column tiles from the left gives a strict
//! rank function i+j. Each wave observes a single immutable matrix and
//! publishes its entire result only on success.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "The plan validates both dimensions and partitions them into disjoint Schur blocks of width at most two"
)]

use super::DenseError;
use super::Mat;
use super::ReducedSylvester;
use crate::cancellation;
use crate::kernels::dd::Dd;
use crate::kernels::par;
use crate::kernels::simd::axpy_f64;

const TILE: usize = 32;
type Block = (usize, usize);
type Vector = [f64; 4];
type Matrix = [Vector; 4];

#[derive(Clone, Copy)]
struct Band<'a> {
    blocks: &'a [Block],
    start: usize,
    end: usize,
}

fn bands(mut blocks: &[Block]) -> Vec<Band<'_>> {
    let mut result = Vec::new();
    while let Some(&(start, _)) = blocks.first() {
        let count = blocks.partition_point(|&(i, w)| i + w - start <= TILE);
        let (i, w) = blocks[count - 1];
        result.push(Band {
            blocks: &blocks[..count],
            start,
            end: i + w,
        });
        blocks = &blocks[count..];
    }
    result
}

fn segment<'a>(
    m: &'a Mat,
    i: usize,
    columns: Band<'_>,
) -> &'a [f64] {
    let offset = i * m.cols;
    &m.data[offset + columns.start..offset + columns.end]
}

impl ReducedSylvester {
    #[allow(
        clippy::single_call_fn,
        reason = "Keep the wave scheduler separate from the Schur basis changes"
    )]
    pub(super) fn solve_reduced(
        &self,
        y: &mut Mat,
    ) -> Result<(), DenseError> {
        cancellation::checkpoint()?;
        if !y.is_finite() {
            return Err(DenseError::NonFinite);
        }
        if y.rows <= TILE && y.cols <= TILE {
            return self.substitute(y, &self.row_blocks, &self.col_blocks);
        }
        let rows = bands(&self.row_blocks);
        let cols = bands(&self.col_blocks);
        let bottom = rows.len() - 1;
        for wave in 0..bottom + cols.len() {
            cancellation::checkpoint()?;
            let first = wave.saturating_sub(bottom);
            let count = (wave + 1).min(cols.len()) - first;
            let position = |index: usize| {
                let col = first + index;
                (rows[bottom - (wave - col)], cols[col])
            };
            // The first wave only solves one diagonal tile. Every extra
            // wave adds approximately TILE predecessor rows or columns.
            let work = (TILE * TILE * TILE).saturating_mul(wave + 1);
            let grain = crate::execution::host_environment()
                .parallel_min_work()
                .div_ceil(work)
                .max(2);
            let results = par::try_map_indexed(count, grain, |index| {
                let (r, c) = position(index);
                self.solve_tile(y, r, c)
            })?;
            cancellation::checkpoint()?;
            for (index, tile) in results.into_iter().enumerate() {
                let (r, c) = position(index);
                for (i, src) in (r.start..r.end).zip(tile.data.chunks_exact(tile.cols)) {
                    let offset = i * y.cols;
                    y.data[offset + c.start..offset + c.end].copy_from_slice(src);
                }
            }
        }
        Ok(())
    }

    #[allow(
        clippy::single_call_fn,
        reason = "A tile owns its right-hand side until the wave commits"
    )]
    fn solve_tile(
        &self,
        y: &Mat,
        rows: Band<'_>,
        cols: Band<'_>,
    ) -> Result<Mat, DenseError> {
        let r = &self.left.t;
        let s = &self.right.t;
        let width = cols.end - cols.start;
        let mut tile = Mat::zeros(rows.end - rows.start, width);
        // F_ij <- F_ij - R_i,below Y_below,j - Y_i,left S_left,j.
        // Stream contiguous rows, never form a packed copy of a whole panel.
        for (i, dst) in (rows.start..rows.end).zip(tile.data.chunks_exact_mut(width)) {
            cancellation::checkpoint()?;
            dst.copy_from_slice(segment(y, i, cols));
            for k in rows.end..r.rows {
                axpy_f64(-r.at(i, k), segment(y, k, cols), dst);
            }
            for l in 0..cols.start {
                axpy_f64(-y.at(i, l), segment(s, l, cols), dst);
            }
        }
        self.substitute(&mut tile, rows.blocks, cols.blocks)?;
        Ok(tile)
    }

    fn substitute(
        &self,
        tile: &mut Mat,
        rows: &[Block],
        cols: &[Block],
    ) -> Result<(), DenseError> {
        let r = &self.left.t;
        let s = &self.right.t;
        let top = rows[0].0;
        let left = cols[0].0;
        for &(j, w) in cols {
            cancellation::checkpoint()?;
            for &(i, h) in rows.iter().rev() {
                let mut rhs = [0.0; 4];
                for dj in 0..w {
                    for di in 0..h {
                        let row = i + di - top;
                        let col = j + dj - left;
                        let mut value = tile.at(row, col);
                        for k in i + h - top..tile.rows {
                            value -= r.at(i + di, top + k) * tile.at(k, col);
                        }
                        for l in 0..j - left {
                            value -= tile.at(row, l) * s.at(left + l, j + dj);
                        }
                        if !value.is_finite() {
                            return Err(DenseError::NonFinite);
                        }
                        rhs[dj * h + di] = value;
                    }
                }
                if h == 1 && w == 1 {
                    let a = r.at(i, i);
                    let b = s.at(j, j);
                    let sum = a + b;
                    if sum == 0.0 {
                        return Err(DenseError::Singular);
                    }
                    let value = if sum.is_finite() {
                        rhs[0] / sum
                    } else {
                        (0.5 * rhs[0]) / (0.5 * a + 0.5 * b)
                    };
                    if !value.is_finite() {
                        return Err(DenseError::NonFinite);
                    }
                    tile.set(i - top, j - left, value);
                } else {
                    let x = solve_pair(r, s, (i, h), (j, w), rhs)?;
                    for dj in 0..w {
                        for di in 0..h {
                            tile.set(i + di - top, j + dj - left, x[dj * h + di]);
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

// Complete pivoting on the local Kronecker sum. Store both permutations:
// P A Q = L U, so a correction solve is Q U^-1 L^-1 P r.
struct Factor {
    lu: Matrix,
    rows: [usize; 4],
    cols: [usize; 4],
    n: usize,
}

impl Factor {
    #[allow(
        clippy::single_call_fn,
        reason = "The same factorization serves the solution and the residual correction"
    )]
    fn new(
        mut lu: Matrix,
        n: usize,
    ) -> Result<Self, DenseError> {
        let mut rows = [0, 1, 2, 3];
        let mut cols = rows;
        for k in 0..n {
            let (mut p, mut q) = (k, k);
            for i in k..n {
                for j in k..n {
                    if lu[i][j].abs() > lu[p][q].abs() {
                        (p, q) = (i, j);
                    }
                }
            }
            if lu[p][q] == 0.0 {
                return Err(DenseError::Singular);
            }
            lu.swap(k, p);
            rows.swap(k, p);
            for row in &mut lu[..n] {
                row.swap(k, q);
            }
            cols.swap(k, q);
            for i in k + 1..n {
                lu[i][k] /= lu[k][k];
                for j in k + 1..n {
                    lu[i][j] -= lu[i][k] * lu[k][j];
                }
            }
        }
        Ok(Self { lu, rows, cols, n })
    }

    fn solve(
        &self,
        rhs: Vector,
    ) -> Vector {
        let mut y = [0.0; 4];
        let mut x = [0.0; 4];
        for i in 0..self.n {
            y[i] = rhs[self.rows[i]];
            for k in 0..i {
                y[i] -= self.lu[i][k] * y[k];
            }
        }
        for i in (0..self.n).rev() {
            for k in i + 1..self.n {
                y[i] -= self.lu[i][k] * y[k];
            }
            y[i] /= self.lu[i][i];
            x[self.cols[i]] = y[i];
        }
        x
    }
}

fn residual(
    a: &Matrix,
    n: usize,
    rhs: Vector,
    x: Vector,
) -> (Vector, f64) {
    let mut r = [0.0; 4];
    let mut norm = 0.0_f64;
    for i in 0..n {
        let mut value = Dd::from_f64(rhs[i]);
        for j in 0..n {
            value -= Dd::from_f64(a[i][j]) * Dd::from_f64(x[j]);
        }
        if !value.is_finite() {
            return (r, f64::INFINITY);
        }
        r[i] = value.to_f64();
        norm = norm.max(r[i].abs());
    }
    (r, norm)
}

#[allow(
    clippy::single_call_fn,
    reason = "Only Schur pairs require the Kronecker-sum solver"
)]
fn solve_pair(
    r: &Mat,
    s: &Mat,
    (i, h): Block,
    (j, w): Block,
    mut rhs: Vector,
) -> Result<Vector, DenseError> {
    // At most three elimination stages each double the element bound.
    // Use binary shifts before summing coefficients to preserve cancellation.
    let mut peak = 0.0_f64;
    for (m, first, size) in [(r, i, h), (s, j, w)] {
        for p in first..first + size {
            for q in first..first + size {
                peak = peak.max(m.at(p, q).abs());
            }
        }
    }
    let scale = if peak >= f64::MAX / 16.0 {
        1.0 / 32.0
    } else if peak < f64::MIN_POSITIVE.sqrt() {
        f64::from_bits((1023 + 480) << 52)
    } else {
        1.0
    };
    for value in &mut rhs {
        *value *= scale;
        if !value.is_finite() {
            return Err(DenseError::NonFinite);
        }
    }
    let n = h * w;
    let mut a = [[0.0; 4]; 4];
    for dj in 0..w {
        for di in 0..h {
            let row = dj * h + di;
            for k in 0..h {
                a[row][dj * h + k] += r.at(i + di, i + k) * scale;
            }
            for l in 0..w {
                a[row][l * h + di] += s.at(j + l, j + dj) * scale;
            }
        }
    }
    let factor = Factor::new(a, n)?;
    // Bound growth during forward substitution independently of the
    // coefficient scale. Restore the solution once refinement has finished.
    let restore = if rhs.iter().any(|b| b.abs() >= f64::MAX / 16.0) {
        for b in &mut rhs {
            *b *= 1.0 / 32.0;
        }
        32.0
    } else {
        1.0
    };
    let mut x = factor.solve(rhs);
    if !x.iter().all(|v| v.is_finite()) {
        return Err(DenseError::NonFinite);
    }
    // A refinement is optional and accepted only on a strict decrease in
    // the local residual. Its products can exceed the f64 exponent range
    // even for a finite initial solution, in which case no comparison is safe.
    let (defect, before) = residual(&a, n, rhs, x);
    if before.is_finite() && before > 0.0 {
        let delta = factor.solve(defect);
        let trial = std::array::from_fn(|k| x[k] + delta[k]);
        if trial.iter().all(|v| v.is_finite()) && residual(&a, n, rhs, trial).1 < before {
            x = trial;
        }
    }
    for value in &mut x {
        *value *= restore;
        if !value.is_finite() {
            return Err(DenseError::NonFinite);
        }
    }
    Ok(x)
}
