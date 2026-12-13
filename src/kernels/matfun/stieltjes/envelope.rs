//! Scalar recurrences for a family of shifted residuals. The derivatives
//! are with respect to the shift, not the Lanczos step number.

use super::Function;
use super::Measure;
use super::Target;
use crate::kernels::dense::DenseError;
use crate::kernels::exact_eq;

/// One `LDLᵀ` pivot, its derivative and the two log determinants needed by
/// the envelope. Neither the determinant nor the residual product has to
/// fit in a floating-point number.
#[derive(Clone, Copy)]
pub(super) struct Envelope {
    pivot: f64,
    log_derivative: f64,
    log_trace_inverse: f64,
    log_residual: f64,
}

fn log_sum(
    x: f64,
    y: f64,
) -> f64 {
    x.max(y) + (-(x - y).abs()).exp().ln_1p()
}

// Log of (1 - exp(-x))/x for x >= 0, including the removable singularity.
fn log_ratio(x: f64) -> f64 {
    if x == 0.0 {
        0.0
    } else {
        (-(-x).exp_m1() / x).ln()
    }
}

impl Function {
    // log(d |f[a,d]|) with x = log(a) and y = log(d). Factor the larger
    // exponential from each difference independently. Close arguments use
    // expm1, and when they coincide this gives d |f'(d)| directly.
    fn log_weight(
        self,
        x: f64,
        y: f64,
    ) -> f64 {
        let distance = (x - y).abs();
        let denominator = (x - y).max(0.0) + log_ratio(distance);
        match self {
            | Self::Log => -denominator,
            | Self::Power(p) if exact_eq(p, -1.0) => -x,
            | Self::Power(p) => {
                (p * x).max(p * y) + p.abs().ln() + log_ratio(p.abs() * distance) - denominator
            },
        }
    }
}

impl Envelope {
    pub(super) const fn new(log_norm: f64) -> Self {
        Self {
            pivot: 1.0,
            log_derivative: 0.0,
            log_trace_inverse: f64::NEG_INFINITY,
            log_residual: log_norm,
        }
    }

    pub(super) fn extend(
        &mut self,
        diagonal: f64,
        previous: f64,
        residual: f64,
        target: Target,
        floor: f64,
        measure: Measure,
    ) -> Result<f64, DenseError> {
        // p_j = alpha_j + shift - beta_{j-1}²/p_{j-1}
        // p'_j = 1 + (beta_{j-1}/p_{j-1})² p'_{j-1}
        // tr((T+sI)^-1) = d/ds log(det(T+sI)) = sum_j p'_j/p_j.
        let shifted = diagonal + target.shift;
        let quotient = previous / self.pivot;
        let pivot = if quotient.is_finite() {
            (-quotient).mul_add(previous, shifted)
        } else {
            // The quotient alone can overflow even with a finite correction.
            let scaled = previous / self.pivot.sqrt();
            (-scaled).mul_add(scaled, shifted)
        };
        if !pivot.is_finite() {
            return Err(DenseError::NoConvergence);
        }
        if pivot <= 0.0 {
            return Err(DenseError::Singular);
        }
        self.log_derivative = log_sum(
            0.0,
            2.0 * (previous.ln() - self.pivot.ln()) + self.log_derivative,
        );
        self.pivot = pivot;
        let log_pivot = pivot.ln();
        self.log_trace_inverse = log_sum(self.log_trace_inverse, self.log_derivative - log_pivot);
        if residual == 0.0 {
            return Ok(0.0);
        }
        self.log_residual += residual.ln() - log_pivot;
        if let Function::Power(p) = target.function
            && (p == 0.0
                || (exact_eq(p, 1.0) && (previous > 0.0 || matches!(measure, Measure::Quadratic))))
        {
            // Gauss is exact for affine functions even at dimension one.
            // A vector action needs two directions for the linear term.
            return Ok(0.0);
        }
        let multiplicity: f64 = match measure {
            | Measure::Action => 1.0,
            | Measure::Quadratic => 2.0,
        };
        let log_d = -self.log_trace_inverse - multiplicity.ln();
        let log_bound = multiplicity * self.log_residual
            + target
                .function
                .log_weight((floor + target.shift).ln(), log_d);
        if !log_bound.is_finite() {
            return Err(DenseError::NoConvergence);
        }
        // Overflow means this iterate needs further work. Reserve a zero
        // estimate for exact breakdown or a polynomial reproduced exactly.
        Ok(log_bound.exp().max(f64::from_bits(1)))
    }
}
