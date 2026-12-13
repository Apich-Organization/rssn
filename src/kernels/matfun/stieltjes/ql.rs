//! Implicitly shifted QL for a positive tridiagonal matrix. Applying each
//! rotation to all eigenvectors would cost cubic work. Track only the first
//! row of Q and, for vector actions, keep a tape for applying Q in reverse
//! sweep order. Each target needs linear work per sweep.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    reason = "QL acts on adjacent pairs in a validated, nonempty tridiagonal block"
)]

use super::Function;
use super::Measure;
use super::Target;
use crate::kernels::dense::DenseError;
use crate::kernels::par::sum_kahan_fixed;

struct Sweep {
    end: usize,
    // Rotation pairs in descending order of the left column index.
    rotations: Vec<(f64, f64)>,
}

pub(super) struct Spectrum {
    values: Vec<f64>,
    first_row: Vec<f64>,
    tape: Vec<Sweep>,
}

impl Spectrum {
    pub(super) fn factor(
        diagonal: &[f64],
        off: &[f64],
        floor: f64,
        measure: Measure,
    ) -> Result<Self, DenseError> {
        let n = diagonal.len();
        if n == 0 || off.len() != n {
            return Err(DenseError::Shape);
        }
        // Diagonalize T itself, adding each shift only at evaluation.
        // Adding a very large common shift here can cause premature
        // deflation even when the requested tolerance resolves the spread.
        let mut d = diagonal.to_vec();
        let peak = d.iter().copied().fold(0.0, f64::max);
        let scale = if peak == 0.0 { 1.0 } else { peak };
        // Keep the Wilkinson shift and bulge near unit scale. off[n-1]
        // stores the outgoing Lanczos residual, not an entry of T.
        for value in &mut d {
            *value /= scale;
        }
        let mut e: Vec<_> = off.iter().map(|x| x / scale).collect();
        e[n - 1] = 0.0;
        let mut first_row = vec![0.0; n];
        first_row[0] = 1.0;
        let mut tape = Vec::new();
        for left in 0..n {
            let mut last_end = n;
            let mut stalled = 0;
            loop {
                crate::cancellation::checkpoint()?;
                let mut end = left;
                while end + 1 < n {
                    let threshold = f64::EPSILON * d[end].abs().sqrt() * d[end + 1].abs().sqrt();
                    if e[end].abs() <= threshold {
                        e[end] = 0.0;
                        break;
                    }
                    end += 1;
                }
                if end == left {
                    break;
                }
                if end < last_end {
                    last_end = end;
                    stalled = 0;
                }
                stalled += 1;
                if stalled > 2 * f64::MANTISSA_DIGITS {
                    return Err(DenseError::NoConvergence);
                }
                // Wilkinson eigenvalue of the leading two by two block
                // nearest d[left]. Chase the bulge from the opposite end.
                let delta = 0.5 * (d[left + 1] - d[left]);
                let edge = e[left];
                let divisor = delta + delta.hypot(edge).copysign(delta);
                let mut g = (d[end] - d[left]) + edge * (edge / divisor);
                let (mut s, mut c, mut correction) = (1.0, 1.0, 0.0);
                let mut split = false;
                let mut rotations = Vec::new();
                if matches!(measure, Measure::Action) {
                    rotations.reserve_exact(end - left);
                }
                for i in (left..end).rev() {
                    let f = s * e[i];
                    let b = c * e[i];
                    let r = g.hypot(f);
                    e[i + 1] = r;
                    if r == 0.0 {
                        d[i + 1] -= correction;
                        split = true;
                        break;
                    }
                    c = g / r;
                    s = f / r;
                    g = d[i + 1] - correction;
                    let update = (d[i] - g) * s + 2.0 * c * b;
                    correction = s * update;
                    d[i + 1] = g + correction;
                    g = c * update - b;
                    let (u, v) = (first_row[i], first_row[i + 1]);
                    first_row[i] = c * u - s * v;
                    first_row[i + 1] = s * u + c * v;
                    if matches!(measure, Measure::Action) {
                        rotations.push((c, s));
                    }
                }
                if !rotations.is_empty() {
                    tape.push(Sweep { end, rotations });
                }
                if !split {
                    d[left] -= correction;
                    e[left] = g;
                }
                e[end] = 0.0;
            }
        }
        for value in &mut d {
            *value *= scale;
            if !value.is_finite() {
                return Err(DenseError::NoConvergence);
            }
            if floor - *value > 64.0 * f64::EPSILON * scale * n as f64 {
                // A failed lower-bound check invalidates the error estimate.
                return Err(DenseError::Singular);
            }
        }
        Ok(Self {
            values: d,
            first_row,
            tape,
        })
    }

    pub(super) fn evaluate(
        &self,
        target: Target,
        norm: f64,
        measure: Measure,
    ) -> Result<Vec<f64>, DenseError> {
        let mut coefficients = Vec::with_capacity(self.values.len());
        // When the spectrum is tightly clustered, remove a scalar multiple
        // of I before rotating. This preserves the small off-diagonal part
        // even for shifts much larger than the spectral spread.
        let reference = self.values[0];
        let anchor = reference + target.shift;
        if anchor <= 0.0 {
            return Err(DenseError::Singular);
        }
        let centered = self
            .values
            .iter()
            .all(|&x| (x - reference).abs() <= 0.5 * anchor);
        let constant = if centered {
            target.function.value(anchor)
        } else {
            0.0
        };
        for (&value, &weight) in self.values.iter().zip(&self.first_row) {
            let lambda = value + target.shift;
            if lambda <= 0.0 {
                return Err(DenseError::Singular);
            }
            if !lambda.is_finite() {
                return Err(DenseError::NoConvergence);
            }
            let delta = if centered {
                let ratio = ((value - reference) / anchor).ln_1p();
                match target.function {
                    | Function::Log => ratio,
                    | Function::Power(p) => constant * (p * ratio).exp_m1(),
                }
            } else {
                target.function.value(lambda)
            };
            coefficients.push(weight * delta);
        }
        if matches!(measure, Measure::Quadratic) {
            let first = sum_kahan_fixed(coefficients.len(), 256, usize::MAX, |i| {
                self.first_row[i] * coefficients[i]
            });
            coefficients.truncate(1);
            coefficients[0] = first;
        } else {
            for sweep in self.tape.iter().rev() {
                crate::cancellation::checkpoint()?;
                let start = sweep.end - sweep.rotations.len();
                for (i, &(c, s)) in (start..sweep.end).zip(sweep.rotations.iter().rev()) {
                    let (u, v) = (coefficients[i], coefficients[i + 1]);
                    coefficients[i] = c * u + s * v;
                    coefficients[i + 1] = c * v - s * u;
                }
            }
        }
        coefficients[0] += constant;
        for value in &mut coefficients {
            *value *= norm;
        }
        Ok(coefficients)
    }
}
