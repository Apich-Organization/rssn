//! Low-rank estimates of the derivative of the fine-minus-coarse flow.
//!
//! Given a new pair `(x, D(x))`, `D = F - G`, form columns `s_j = x - x_j`
//! and `y_j = D(x) - D(x_j)` against recent samples, newest first. Modified
//! Gram-Schmidt on `S` with a second pass also transforms `Y` into `Z = Y R^-1`.
//! For the retained independent columns `S = QR`, `B = Z Q^T` is the minimum
//! Frobenius norm solution of `B S = Y`. No dense state-by-state matrix is
//! formed. In exact arithmetic `||B||_F² = sum_j ||z_j||²`.

use super::SecantOptions;
use crate::kernels::ode_contract;
use std::collections::VecDeque;

struct Sample {
    input: Vec<f64>,
    defect: Vec<f64>,
}

struct Direction {
    q: Vec<f64>,
    z: Vec<f64>,
}

#[derive(Default)]
pub(super) struct Model {
    samples: VecDeque<Sample>,
    directions: Vec<Direction>,
}

pub(super) struct Fit {
    sample: Sample,
    directions: Vec<Direction>,
    dropped: usize,
}

fn norm(values: &[f64]) -> f64 {
    ode_contract::rms(values.iter().copied(), values.len()) * (values.len() as f64).sqrt()
}

fn dot(
    a: &[f64],
    b: &[f64],
) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

fn difference(
    a: &[f64],
    b: &[f64],
) -> Vec<f64> {
    a.iter().zip(b).map(|(x, y)| x - y).collect()
}

fn direction(
    current: &Sample,
    older: &Sample,
    previous: &[Direction],
) -> Option<Direction> {
    let mut q = difference(&current.input, &older.input);
    let mut z = difference(&current.defect, &older.defect);
    let original = norm(&q);
    // A displacement of a few ulps is dominated by interface rounding.
    let noise = 32.0 * f64::EPSILON * norm(&current.input).max(norm(&older.input));
    if !original.is_finite() || original <= noise {
        return None;
    }
    for _ in 0..2 {
        for column in previous {
            let coefficient = dot(&q, &column.q);
            for (dst, src) in q.iter_mut().zip(&column.q) {
                *dst -= coefficient * src;
            }
            for (dst, src) in z.iter_mut().zip(&column.z) {
                *dst -= coefficient * src;
            }
        }
    }
    let length = norm(&q);
    if !length.is_finite() || length <= f64::EPSILON.sqrt() * original {
        return None;
    }
    for value in q.iter_mut().chain(&mut z) {
        *value /= length;
    }
    Some(Direction { q, z })
}

impl Model {
    // Fit on the fine worker. Only the small rank-by-vector application is
    // left for the serial correction pass.
    pub(super) fn fit(
        &self,
        input: &[f64],
        fine: &[f64],
        coarse: &[f64],
        options: SecantOptions,
    ) -> Fit {
        let sample = Sample {
            input: input.to_vec(),
            defect: difference(fine, coarse),
        };
        let mut directions = Vec::new();
        let mut gain = 0.0_f64;
        for old in self.samples.iter().rev() {
            if let Some(candidate) = direction(&sample, old, &directions) {
                let proposed = gain.hypot(norm(&candidate.z));
                if proposed <= options.max_gain {
                    gain = proposed;
                    directions.push(candidate);
                }
            }
        }
        let dropped = self.samples.len() - directions.len();
        Fit {
            sample,
            directions,
            dropped,
        }
    }

    pub(super) fn commit(
        &mut self,
        fit: Fit,
        memory: usize,
    ) -> usize {
        self.directions = fit.directions;
        if self.samples.len() >= memory.min(fit.sample.input.len()) {
            self.samples.pop_front();
        }
        self.samples.push_back(fit.sample);
        fit.dropped
    }

    pub(super) fn retire_basis(&mut self) {
        self.directions.clear();
    }

    pub(super) fn predict(
        &self,
        new: &[f64],
    ) -> Option<Vec<f64>> {
        if self.directions.is_empty() {
            return None;
        }
        let last = self.samples.back()?;
        let delta = difference(new, &last.input);
        let mut change = vec![0.0; new.len()];
        for direction in &self.directions {
            let projection = dot(&delta, &direction.q);
            for (dst, component) in change.iter_mut().zip(&direction.z) {
                *dst += projection * component;
            }
        }
        Some(change)
    }
}
