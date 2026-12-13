//! Row interpolation with complete residual pivoting and interleaved maxvol.
//!
//! The invariant after each pivot or exchange is A = C A[I,:] + E,
//! C[I,:] = identity, E[I,:] = 0. At an exchange, A[I,:] changes, so it
//! is critical to update E as well as C before choosing the next pivot.

use super::CrossError;
use super::TrainError;
use super::allocate;
use super::checkpoint;
use super::par;

const VOLUME_FACTOR: f64 = 1.25;

pub(super) struct Interpolation {
    pub(super) rows: Vec<usize>,
    pub(super) weights: Vec<f64>,
    pub(super) capped: bool,
    pub(super) defect: f64,
    pub(super) witness: usize,
    pub(super) row_errors: Vec<f64>,
    pub(super) exchanges: usize,
}

struct Panel {
    residual: Vec<f64>,
    columns: usize,
    weights: Vec<f64>,
    stride: usize,
    basis: Vec<usize>,
}

fn peak(values: &[f64]) -> Result<(usize, f64), CrossError> {
    const BLOCK: usize = 8192;
    if values.len() < 4 * BLOCK {
        return block_peak(values);
    }
    let blocks = par::try_map_indexed(values.len().div_ceil(BLOCK), 4, |i| {
        let start = i * BLOCK;
        block_peak(&values[start..(start + BLOCK).min(values.len())])
    })?;
    let mut best = (0, 0.0);
    for (i, (offset, magnitude)) in blocks.into_iter().enumerate() {
        if magnitude > best.1 {
            best = (i * BLOCK + offset, magnitude);
        }
    }
    Ok(best)
}

fn block_peak(values: &[f64]) -> Result<(usize, f64), CrossError> {
    let mut best = (0, 0.0);
    for (i, &value) in values.iter().enumerate() {
        if !value.is_finite() {
            return Err(TrainError::Overflow.into());
        }
        if value.abs() > best.1 {
            best = (i, value.abs());
        }
    }
    Ok(best)
}

impl Panel {
    // When appending, u = E[:,q] / E[p,q]. When exchanging, u = C[:,j] / C[p,j].
    // Both operations use E' = E - u E[p,:] and C' = C - u C[p,:] + u e_j^T.
    fn replace(
        &mut self,
        pivot: usize,
        source: Option<usize>,
        slot: usize,
    ) {
        let n = self.columns;
        let s = self.stride;
        let rank = self.basis.len().max(slot + 1);
        let pivot_residual = self.residual[pivot * n..(pivot + 1) * n].to_vec();
        let pivot_weights = self.weights[pivot * s..pivot * s + rank].to_vec();
        let divisor = source.map_or(pivot_weights[slot], |q| pivot_residual[q]);
        // Use the new coefficient column as scratch for the residual update.
        // In both parallel loops each row has a single writer, including the
        // pivot row, whose multiplier is exactly one.
        let residual = &self.residual;
        par::for_chunks_mut(
            &mut self.weights,
            s,
            32768_usize.div_ceil(rank),
            |i, row| {
                let factor = source.map_or(row[slot], |q| residual[i * n + q]) / divisor;
                if factor != 0.0 {
                    for (value, &basis) in row.iter_mut().zip(&pivot_weights) {
                        *value -= factor * basis;
                    }
                }
                row[slot] = factor;
            },
        );
        let weights = &self.weights;
        par::for_chunks_mut(&mut self.residual, n, 32768_usize.div_ceil(n), |i, row| {
            let factor = weights[i * s + slot];
            if factor != 0.0 {
                for (value, &basis) in row.iter_mut().zip(&pivot_residual) {
                    *value -= factor * basis;
                }
            }
            if let Some(q) = source {
                row[q] = 0.0;
            }
        });
        if slot == self.basis.len() {
            self.basis.push(pivot);
        } else {
            self.basis[slot] = pivot;
        }
    }

    fn improve_volume(&mut self) -> Result<usize, CrossError> {
        // Immediately after appending, |C| <= 2 tau. By Hadamard, the largest
        // possible volume ratio is (2 tau sqrt(r))^r. Each exchange gains >tau.
        let rank = self.basis.len() as f64;
        let limit =
            (rank * (2.0 * VOLUME_FACTOR * rank.sqrt()).ln() / VOLUME_FACTOR.ln()).ceil() as usize;
        let mut swaps = 0;
        loop {
            let (index, magnitude) = peak(&self.weights)?;
            if magnitude <= VOLUME_FACTOR {
                return Ok(swaps);
            }
            if swaps >= limit {
                return Err(CrossError::UnstableExchange);
            }
            checkpoint()?;
            self.replace(index / self.stride, None, index % self.stride);
            swaps += 1;
        }
    }
}

pub(super) fn interpolate<const FORWARD: bool>(
    mut values: Vec<f64>,
    columns: usize,
    max_rank: usize,
    tolerance: f64,
) -> Result<Interpolation, CrossError> {
    let rows = values.len() / columns;
    let stride = rows.min(columns).min(max_rank);
    let scale = peak(&values)?.1;
    if scale == 0.0 {
        // Positive TT bond sizes require one row even for a zero panel.
        let mut weights = allocate(&[rows])?;
        weights[0] = 1.0;
        return Ok(Interpolation {
            rows: vec![0],
            weights,
            capped: false,
            defect: 0.0,
            witness: 0,
            row_errors: if FORWARD {
                allocate(&[rows])?
            } else {
                Vec::new()
            },
            exchanges: 0,
        });
    }
    par::for_chunks_mut(&mut values, 2048, 8, |_, chunk| {
        for v in chunk {
            *v /= scale;
        }
    });
    let mut panel = Panel {
        residual: values,
        columns,
        weights: allocate(&[rows, stride])?,
        stride,
        basis: Vec::new(),
    };
    let mut exchanges: usize = 0;
    let (witness, defect, capped) = loop {
        checkpoint()?;
        let (index, magnitude) = peak(&panel.residual)?;
        let rank = panel.basis.len();
        if magnitude <= tolerance.max(8.0 * f64::EPSILON * rank as f64) {
            break (index, magnitude, false);
        }
        if rank == stride {
            break (index, magnitude, true);
        }
        panel.replace(index / columns, Some(index % columns), rank);
        exchanges = exchanges
            .checked_add(panel.improve_volume()?)
            .ok_or(TrainError::Overflow)?;
    };
    let rank = panel.basis.len();
    if rank < stride {
        for row in 1..rows {
            panel
                .weights
                .copy_within(row * stride..row * stride + rank, row * rank);
        }
        panel.weights.truncate(rows * rank);
        panel.weights.shrink_to_fit();
    }
    let mut row_errors = Vec::new();
    if FORWARD {
        row_errors = allocate(&[rows])?;
        for (error, row) in row_errors
            .iter_mut()
            .zip(panel.residual.chunks_exact(columns))
        {
            *error = scale * row.iter().fold(0.0_f64, |maximum, x| maximum.max(x.abs()));
        }
    }
    Ok(Interpolation {
        row_errors,
        rows: panel.basis,
        weights: panel.weights,
        capped,
        defect,
        witness,
        exchanges,
    })
}
