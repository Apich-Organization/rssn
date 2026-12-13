//! # Shifted fractional powers and logarithms in one Lanczos space
//!
//! [`actions`] evaluates `f(A+sI)b` and [`quadratic_forms`] evaluates
//! `bᵀ f(A+sI)b`. All targets share the original, unshifted matrix-free
//! operator. For instance, use `|x, y| csr.matvec(x, y)` with a square,
//! validated symmetric [`crate::kernels::krylov::Csr`] to compute a family
//! of regularized inverse square roots. The quadratic path also gives
//! Gauss estimates for individual log-determinant probes. [`traces`]
//! combines these with sequential confidence intervals for a whole family
//! of traces, including log determinants.
//!
//! ```
//! use rssn::kernels::krylov::Csr;
//! use rssn::kernels::matfun::stieltjes::Function;
//! use rssn::kernels::matfun::stieltjes::Options;
//! use rssn::kernels::matfun::stieltjes::Storage;
//! use rssn::kernels::matfun::stieltjes::Target;
//! use rssn::kernels::matfun::stieltjes::actions;
//!
//! let a = Csr::from_triplets(
//!     2,
//!     2,
//!     &[(0, 0, 2.0), (0, 1, -1.0), (1, 0, -1.0), (1, 1, 2.0)],
//! );
//! // The unshifted eigenvalues are 1 and 3.
//! let batch = actions(
//!     |x, y| a.matvec(x, y),
//!     &[1.0, 0.0],
//!     &[
//!         Target {
//!             function: Function::Power(-0.5),
//!             shift: 0.0,
//!             tolerance: 1e-10,
//!         },
//!         Target {
//!             function: Function::Log,
//!             shift: 0.5,
//!             tolerance: 1e-10,
//!         },
//!     ],
//!     Options {
//!         lower_bound: 1.0,
//!         max_steps: 2,
//!         storage: Storage::Reorthogonalize,
//!     },
//! )?;
//! assert_eq!(batch.matvecs, 2);
//! # Ok::<(), rssn::kernels::dense::DenseError>(())
//! ```
//!
//! ## A scalar bound for the whole Stieltjes integral
//!
//! Assume `A >= a I`, `a+s > 0`, and exact arithmetic. Let `T` be the
//! Lanczos tridiagonal, `β_m` the outgoing coefficient and `B = T+sI`.
//! For the projected shifted solve, the residual norm has a cofactor formula
//!
//! ```text
//! r(s+t) = ||b|| β_1 ... β_m / det(B+tI)
//!        = r(s) / product_i (1 + t / lambda_i(B)),   t >= 0.
//! ```
//!
//! The norm of the solution error is at most `r(s+t)/(a+s+t)`. For the
//! quadratic form, Galerkin orthogonality turns its error into the squared
//! energy norm, bounded by `r(s+t)^2/(a+s+t)`. Take `k=1` or `2` respectively.
//! Keeping the constant and linear terms of the positive determinant product
//! raised to the k-th power gives
//!
//! ```text
//! r(s+t)^k <= r(s)^k d/(d+t),    d = 1/(k tr(B^-1)).
//! ```
//!
//! In the resolvent representation of a fractional power or log, the
//! constant part cancels and the measure has one sign. Integrating the
//! bound therefore gives `r(s)^k d |f[a+s,d]|`, where the brackets denote
//! a divided difference with the derivative at coincidence. The estimate
//! uses differentiated `LDLᵀ` pivots, one scalar update per shift and
//! Lanczos step. No quadrature grid or sequence of trial eigensolves is
//! needed. The reciprocal is the point mass at zero. Constant and linear
//! functions are handled by polynomial exactness.
//!
//! These estimates control projection error under the stated spectral
//! assumption. They exclude roundoff, loss of orthogonality and errors
//! in the operator. They are **not** floating-point interval certificates.

#![allow(
    clippy::single_call_fn,
    reason = "separate phases of the projected solve have distinct numerical invariants"
)]

mod envelope;
mod lanczos;
mod ql;
mod stochastic;
#[cfg(test)]
mod tests;

use crate::kernels::dense::DenseError;
use crate::kernels::dense::solve_spd_tridiagonal;
use crate::kernels::exact_eq;
use crate::kernels::par;
use lanczos::Projection;
use ql::Spectrum;
pub use stochastic::Sampling;
pub use stochastic::TraceBatch;
pub use stochastic::TraceEstimate;
pub use stochastic::TraceTarget;
pub use stochastic::traces;

/// Scalar function applied to the shifted positive spectrum.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Function {
    /// Natural logarithm.
    Log,
    /// Real power with exponent in `[-1,1]`, including the inverse.
    Power(f64),
}

/// One request in a shared projection.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Target {
    /// Scalar spectral function.
    pub function: Function,
    /// Nonnegative multiple of the identity added to the operator.
    pub shift: f64,
    /// Positive absolute tolerance for this output.
    pub tolerance: f64,
}

/// Memory policy for the common Lanczos recurrence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Storage {
    /// Store the basis and apply two passes of modified Gram-Schmidt.
    /// Uses `O(nm)` basis storage and `m` operator calls.
    Reorthogonalize,
    /// Three-term recurrence without full reorthogonalization. Vector
    /// reconstruction repeats the first `m-1` steps with the same operator,
    /// verifying the recurrence coefficients. Uses `O(n)` basis storage.
    /// Loss of orthogonality can require more steps than the ambient
    /// dimension. Quadratic forms need only the first pass.
    Replay,
}

/// Lanczos controls for a batch of targets.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Options {
    /// Caller-supplied nonnegative lower bound on the spectrum of A.
    /// Each target must have `lower_bound + shift > 0`.
    pub lower_bound: f64,
    /// Positive maximum number of directions before reporting nonconvergence.
    pub max_steps: usize,
    /// Trade basis storage and orthogonalization for operator replay.
    pub storage: Storage,
}

/// A computed value and its individual tolerance check.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Estimate<T> {
    /// Approximation in the original scale of the input vector.
    pub value: T,
    /// Absolute projection error estimate in scalar or Euclidean norm.
    /// See the module documentation for assumptions.
    pub error_estimate: f64,
}

/// Outputs and work of one common projection.
#[derive(Clone, Debug, PartialEq)]
pub struct Batch<T> {
    /// In the order of the input requests.
    pub results: Vec<Estimate<T>>,
    /// Number of projected directions. Zero for a zero vector or a batch
    /// of only zeroth powers.
    pub dimension: usize,
    /// Actual operator calls, including any reconstruction pass.
    pub matvecs: usize,
}

#[derive(Clone, Copy)]
enum Measure {
    Action,
    Quadratic,
}

/// Compute `f(A+sI)b` for all targets, stopping when every Euclidean
/// projection error estimate meets its tolerance.
///
/// `apply` must overwrite
/// its second argument with the product of a fixed symmetric operator and
/// its first argument. With [`Storage::Replay`] it must be reproducible.
///
/// For `m` directions and `q` targets, the projected QL rotation tape
/// costs `O(m²)` storage and its application costs `O(qm²)` work.
/// Inverse-only batches use tridiagonal solves in `O(qm)` work instead.
/// Output vectors take `O(nq)` memory in addition to the chosen basis.
///
/// # Errors
/// Returns [`DenseError::Shape`] for an empty batch, invalid controls or
/// a target outside its domain. Non-finite input or callback output gives
/// [`DenseError::NonFinite`]. Detected spectral violations give
/// [`DenseError::Singular`]. Returns [`DenseError::NoConvergence`] if the
/// tolerance is unmet at the limit, replay disagrees, or numerical evaluation
/// fails. Host cancellation propagates as [`DenseError::Cancelled`].
pub fn actions(
    apply: impl Fn(&[f64], &mut [f64]),
    b: &[f64],
    targets: &[Target],
    options: Options,
) -> Result<Batch<Vec<f64>>, DenseError> {
    let projection = Projection::build(&apply, b, targets, options, Measure::Action)?;
    let dimension = projection.diagonal.len();
    let coefficients = projection.coefficients(targets, options.lower_bound, Measure::Action)?;
    let (values, matvecs) = projection.reconstruct(&apply, b, &coefficients)?;
    let results = values
        .into_iter()
        .zip(projection.errors)
        .zip(targets)
        .map(|((mut value, error_estimate), target)| {
            if target.function.is_constant() {
                value.copy_from_slice(b);
            }
            Estimate {
                value,
                error_estimate,
            }
        })
        .collect();
    Ok(Batch {
        results,
        dimension,
        matvecs,
    })
}

/// Compute `bᵀ f(A+sI)b` for every target. The tolerances are absolute
/// scalar tolerances. The callback has the same contract as [`actions`].
///
/// In exact arithmetic the approximations are lower bounds for negative
/// powers and upper bounds for the log and positive powers. No basis
/// replay or rotation tape is needed. With [`Storage::Replay`] the first
/// pass uses `O(n+m+q)` storage for `m` steps and `q` targets.
///
/// # Errors
/// As for [`actions`].
pub fn quadratic_forms(
    apply: impl Fn(&[f64], &mut [f64]),
    b: &[f64],
    targets: &[Target],
    options: Options,
) -> Result<Batch<f64>, DenseError> {
    let projection = Projection::build(&apply, b, targets, options, Measure::Quadratic)?;
    let dimension = projection.diagonal.len();
    let coefficients = projection.coefficients(targets, options.lower_bound, Measure::Quadratic)?;
    let mut results = Vec::with_capacity(targets.len());
    for (column, error_estimate) in coefficients.into_iter().zip(projection.errors) {
        let value = column.first().ok_or(DenseError::Shape)? * projection.norm;
        if !value.is_finite() {
            return Err(DenseError::NoConvergence);
        }
        results.push(Estimate {
            value,
            error_estimate,
        });
    }
    Ok(Batch {
        results,
        dimension,
        matvecs: dimension,
    })
}

impl Projection {
    fn coefficients(
        &self,
        targets: &[Target],
        floor: f64,
        measure: Measure,
    ) -> Result<Vec<Vec<f64>>, DenseError> {
        let m = self.diagonal.len();
        if m == 0 {
            // Either b is zero or every target is the identity matrix.
            return Ok(vec![vec![self.norm]; targets.len()]);
        }
        let spectral = targets
            .iter()
            .any(|t| !t.function.is_elementary())
            .then(|| Spectrum::factor(&self.diagonal, &self.off, floor, measure))
            .transpose()?;
        // A single tridiagonal spectrum can serve every non-polynomial
        // target. Rational and affine special cases need no rotations.
        let grain = if m >= 128 { 2 } else { usize::MAX };
        par::try_map_indexed(targets.len(), grain, |index| {
            crate::cancellation::checkpoint()?;
            let target = *targets.get(index).ok_or(DenseError::Shape)?;
            let mut column = match target.function {
                | Function::Power(p) if target.function.is_elementary() => {
                    self.elementary(target.shift, p)?
                },
                | _ => {
                    spectral
                        .as_ref()
                        .ok_or(DenseError::Shape)?
                        .evaluate(target, self.norm, measure)?
                },
            };
            if matches!(measure, Measure::Quadratic) {
                column.truncate(1);
                column.shrink_to_fit();
            }
            if column.iter().any(|x| !x.is_finite()) {
                return Err(DenseError::NoConvergence);
            }
            Ok(column)
        })
    }

    fn elementary(
        &self,
        shift: f64,
        p: f64,
    ) -> Result<Vec<f64>, DenseError> {
        let mut rhs = vec![0.0; self.diagonal.len()];
        let first = rhs.first_mut().ok_or(DenseError::Shape)?;
        *first = self.norm;
        if p < 0.0 {
            let diagonal: Vec<_> = self.diagonal.iter().map(|x| x + shift).collect();
            let (_, off) = self.off.split_last().ok_or(DenseError::Shape)?;
            solve_spd_tridiagonal(&diagonal, off, &rhs)
        } else {
            if p > 0.0 {
                *first *= self.diagonal.first().ok_or(DenseError::Shape)? + shift;
                if let Some(second) = rhs.get_mut(1) {
                    *second = self.norm * self.off.first().ok_or(DenseError::Shape)?;
                }
            }
            Ok(rhs)
        }
    }
}

impl Function {
    const fn is_constant(self) -> bool {
        matches!(self, Self::Power(p) if p == 0.0)
    }

    fn is_elementary(self) -> bool {
        matches!(self, Self::Power(p) if p == 0.0 || exact_eq(p.abs(), 1.0))
    }

    fn value(
        self,
        x: f64,
    ) -> f64 {
        match self {
            | Self::Log => x.ln(),
            | Self::Power(p) => x.powf(p),
        }
    }
}
