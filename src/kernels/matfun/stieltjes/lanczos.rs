//! Shared recurrence and reconstruction with an optional basis replay.

use super::Function;
use super::Measure;
use super::Options;
use super::Storage;
use super::Target;
use super::envelope::Envelope;
use crate::kernels::dense::DenseError;
use crate::kernels::exact_eq;
use crate::kernels::vector::axpy;
use crate::kernels::vector::dot_product;
use crate::kernels::vector::norm;

pub(super) struct Projection {
    pub(super) norm: f64,
    pub(super) diagonal: Vec<f64>,
    // Includes the last residual, kept separate from the entries of T
    // when passing the projection to a tridiagonal solver.
    pub(super) off: Vec<f64>,
    pub(super) errors: Vec<f64>,
    basis: Option<Vec<Vec<f64>>>,
}

struct Recurrence {
    previous: Vec<f64>,
    current: Vec<f64>,
    image: Vec<f64>,
    beta: f64,
}

fn inner(
    x: &[f64],
    y: &[f64],
) -> Result<f64, DenseError> {
    dot_product(x, y).map_err(|_| DenseError::Shape)
}

fn add(
    alpha: f64,
    x: &[f64],
    y: &mut [f64],
) -> Result<(), DenseError> {
    axpy(alpha, x, y).map_err(|_| DenseError::Shape)
}

// A subnormal length may have only a handful of significant bits.
// Form the direction after rescaling, separately from storing the norm.
fn normalize(
    vector: &mut [f64],
    mut length: f64,
) {
    if length.is_subnormal() {
        let peak = vector.iter().fold(0.0_f64, |p, x| p.max(x.abs()));
        for value in &mut *vector {
            *value /= peak;
        }
        length = norm(vector);
    }
    for value in vector {
        *value /= length;
    }
}

impl Recurrence {
    fn new(
        b: &[f64],
        length: f64,
    ) -> Self {
        let mut current = b.to_vec();
        normalize(&mut current, length);
        Self {
            previous: vec![0.0; b.len()],
            current,
            image: vec![0.0; b.len()],
            beta: 0.0,
        }
    }

    fn step(
        &mut self,
        apply: &impl Fn(&[f64], &mut [f64]),
        basis: Option<&[Vec<f64>]>,
    ) -> Result<(f64, f64), DenseError> {
        crate::cancellation::checkpoint()?;
        self.image.fill(f64::NAN);
        apply(&self.current, &mut self.image);
        if self.image.iter().any(|x| !x.is_finite()) {
            return Err(DenseError::NonFinite);
        }
        let mut alpha = inner(&self.current, &self.image)?;
        add(-self.beta, &self.previous, &mut self.image)?;
        add(-alpha, &self.current, &mut self.image)?;
        if let Some(history) = basis {
            for _ in 0..2 {
                for direction in history {
                    let projection = inner(direction, &self.image)?;
                    add(-projection, direction, &mut self.image)?;
                }
                let correction = inner(&self.current, &self.image)?;
                alpha += correction;
                add(-correction, &self.current, &mut self.image)?;
            }
        }
        let residual = norm(&self.image);
        if !alpha.is_finite() || !residual.is_finite() {
            return Err(DenseError::NoConvergence);
        }
        Ok((alpha, residual))
    }

    fn advance(
        &mut self,
        residual: f64,
    ) {
        self.beta = residual;
        std::mem::swap(&mut self.previous, &mut self.current);
        std::mem::swap(&mut self.current, &mut self.image);
        normalize(&mut self.current, residual);
    }
}

pub(super) fn validate(
    b: &[f64],
    targets: &[Target],
    options: Options,
) -> Result<f64, DenseError> {
    if !options.lower_bound.is_finite() || b.iter().any(|x| !x.is_finite()) {
        return Err(DenseError::NonFinite);
    }
    if targets.is_empty() || options.max_steps == 0 || options.lower_bound < 0.0 {
        return Err(DenseError::Shape);
    }
    for target in targets {
        if !target.shift.is_finite() || !target.tolerance.is_finite() {
            return Err(DenseError::NonFinite);
        }
        if target.shift < 0.0
            || target.tolerance <= 0.0
            || options.lower_bound + target.shift <= 0.0
        {
            return Err(DenseError::Shape);
        }
        if !(options.lower_bound + target.shift).is_finite() {
            return Err(DenseError::NoConvergence);
        }
        if let Function::Power(p) = target.function {
            if !p.is_finite() {
                return Err(DenseError::NonFinite);
            }
            if !(-1.0..=1.0).contains(&p) {
                return Err(DenseError::Shape);
            }
        }
    }
    let length = norm(b);
    if !length.is_finite() {
        return Err(DenseError::NoConvergence);
    }
    Ok(length)
}

// An inexpensive necessary condition for the supplied spectral bound.
// Factor T - aI incrementally with diagonal roundoff slack. This cannot
// check the operator on directions not reached by the starting vector.
fn check_floor(
    alpha: f64,
    beta: f64,
    previous: f64,
    pivot: f64,
    floor: f64,
) -> Result<f64, DenseError> {
    let slack = (64.0 * f64::EPSILON) * alpha.abs().max(floor);
    let scaled = previous / pivot.sqrt();
    let next = (-scaled).mul_add(scaled, (alpha - floor) + slack);
    if next < 0.0 || (next == 0.0 && beta > 0.0) {
        return Err(DenseError::Singular);
    }
    if !next.is_finite() {
        return Err(DenseError::NoConvergence);
    }
    Ok(next)
}

impl Projection {
    pub(super) fn build(
        apply: &impl Fn(&[f64], &mut [f64]),
        b: &[f64],
        targets: &[Target],
        options: Options,
        measure: Measure,
    ) -> Result<Self, DenseError> {
        crate::cancellation::checkpoint()?;
        let length = validate(b, targets, options)?;
        let mut projection = Self {
            norm: length,
            diagonal: Vec::new(),
            off: Vec::new(),
            errors: vec![0.0; targets.len()],
            basis: match options.storage {
                | Storage::Reorthogonalize => Some(Vec::new()),
                | Storage::Replay => None,
            },
        };
        if length == 0.0 || targets.iter().all(|target| target.function.is_constant()) {
            return Ok(projection);
        }
        let mut state = Recurrence::new(b, length);
        let mut envelopes = vec![Envelope::new(length.ln()); targets.len()];
        let limit = match options.storage {
            | Storage::Reorthogonalize => options.max_steps.min(b.len()),
            | Storage::Replay => options.max_steps,
        };
        let mut pivot = 1.0;
        for _ in 0..limit {
            let (alpha, beta) = state.step(apply, projection.basis.as_deref())?;
            pivot = check_floor(alpha, beta, state.beta, pivot, options.lower_bound)?;
            projection.diagonal.push(alpha);
            projection.off.push(beta);
            if let Some(basis) = &mut projection.basis {
                basis.push(state.current.clone());
            }
            let mut converged = true;
            for ((envelope, &target), error) in envelopes
                .iter_mut()
                .zip(targets)
                .zip(&mut projection.errors)
            {
                *error = envelope.extend(
                    alpha,
                    state.beta,
                    beta,
                    target,
                    options.lower_bound,
                    measure,
                )?;
                converged &= *error <= target.tolerance;
            }
            if converged {
                return Ok(projection);
            }
            state.advance(beta);
        }
        Err(DenseError::NoConvergence)
    }

    pub(super) fn reconstruct(
        &self,
        apply: &impl Fn(&[f64], &mut [f64]),
        b: &[f64],
        coefficients: &[Vec<f64>],
    ) -> Result<(Vec<Vec<f64>>, usize), DenseError> {
        let mut matvecs = self.diagonal.len();
        if matvecs == 0 {
            return Ok((vec![b.to_vec(); coefficients.len()], 0));
        }
        let mut outputs = vec![vec![0.0; b.len()]; coefficients.len()];
        let mut replay = self.basis.is_none().then(|| Recurrence::new(b, self.norm));
        for (index, (&alpha, &beta)) in self.diagonal.iter().zip(&self.off).enumerate() {
            crate::cancellation::checkpoint()?;
            let direction = match (&self.basis, &replay) {
                | (Some(basis), _) => basis.get(index).ok_or(DenseError::Shape)?,
                | (None, Some(state)) => &state.current,
                | (None, None) => return Err(DenseError::Shape),
            };
            for (column, output) in coefficients.iter().zip(&mut outputs) {
                add(
                    *column.get(index).ok_or(DenseError::Shape)?,
                    direction,
                    output,
                )?;
            }
            if let Some(state) = &mut replay
                && index < self.diagonal.len().saturating_sub(1)
            {
                let (diagonal, off) = state.step(apply, None)?;
                if !exact_eq(alpha, diagonal) || !exact_eq(beta, off) {
                    return Err(DenseError::NoConvergence);
                }
                state.advance(beta);
                matvecs = matvecs.checked_add(1).ok_or(DenseError::Shape)?;
            }
        }
        if outputs.iter().flatten().any(|x| !x.is_finite()) {
            return Err(DenseError::NoConvergence);
        }
        Ok((outputs, matvecs))
    }
}
