//! Flexible GCROT with an on-line QR factorization in the image space.
//!
//! The square operator `A` must be linear and fixed during one solve. It can
//! change between calls. Only the solution directions `U` survive the call.
//! On entry, `A U` is recomputed and orthogonalized, transforming `U` by
//! the same operations. A null or dependent image loses its slot.
//!
//! ## Rotated Arnoldi recurrence
//!
//! Maintain `A U = C`, `C^T C = I`, `r = β q` with `q` a unit vector
//! orthogonal to `C`. For the next Arnoldi vector `v` (initially `q`), form
//! `z = M_j(v)`, where the right preconditioner may vary or be nonlinear.
//! Two orthogonalization passes give
//!
//! ```text
//! A z = C g + a q + d v_next,    d >= 0,
//! ρ = hypot(a,d),                (c,s) = (a,d) / ρ.
//! ```
//!
//! Append `(z - U g)/ρ` to `U` and `c q + s v_next` to `C`. This is a
//! Givens rotation of the last two image coordinates. The update
//! `x += β c U_last` leaves `r = β s (s q - c v_next)` orthogonal to
//! **all** image columns, so it minimizes the true residual over this
//! augmented search space in exact arithmetic. Only `q` and `v` are
//! needed in addition to the direction pairs. An orthogonal residual
//! (`c = 0`) still advances Arnoldi even though the iterate does not move.
//!
//! Both orthogonalization passes use batched classical Gram-Schmidt.
//! All coefficients in one pass are independent. Large panels distribute
//! those dot products and the subsequent disjoint row updates over the
//! execution pool, preserving basis order within each row.
//!
//! ## Compression
//!
//! On the image space, `U C^T` is a right inverse. To keep `k` pairs,
//! choose `S^T S = I_k` minimizing `||U(I - S S^T)||_F`. By default `S`
//! must also contain `g = C^T r_initial` when resolvable. The associated
//! solution direction `U g` represents the accumulated correction from
//! the initial guess (or the latest basis reset). Each cycle preserves
//! the preceding correction and its new residual is orthogonal to the
//! enlarged `C`. This makes even a single slot useful for repeated
//! right-hand sides. The remaining
//! columns are the dominant right singular vectors of `U` restricted to
//! `g`'s orthogonal complement. With the constraint disabled all slots
//! target high inverse amplification. This is an inverse approximation
//! criterion, with no assumption that the operator is normal.
//!
//! A streaming QR reduces the tall factor to a small triangular matrix
//! before the SVD. The orthogonal transformation is applied in row tiles.
//! For `p <= min(n, restart + recycle)` live pairs, storage is
//! `O(n p + p²)` plus the incoming directions and `O(n)` scratch.
//! Compression takes `O(n p² + p³)` work and no operator applications.
//!
//! ## Example
//!
//! ```
//! use rssn::kernels::krylov::identity_precond;
//! use rssn::kernels::krylov_ext::GcrotOptions;
//! use rssn::kernels::krylov_ext::RecycleSpace;
//! use rssn::kernels::krylov_ext::fgcrot;
//!
//! let mut space = RecycleSpace::default();
//! let options = GcrotOptions {
//!     recycle: 1,
//!     ..GcrotOptions::default()
//! };
//! for shift in [0.0, 0.125] {
//!     let result = fgcrot(
//!         |x, y| {
//!             y[0] = (2.0 + shift) * x[0] - x[1];
//!             y[1] = x[0] + (3.0 + shift) * x[1];
//!         },
//!         identity_precond,
//!         &[1.0, 2.0],
//!         None,
//!         &options,
//!         &mut space,
//!     )?;
//!     assert!(result.solution.converged);
//! }
//! # Ok::<(), rssn::kernels::krylov_ext::GcrotError>(())
//! ```

use std::fmt;

use super::axpy;
use super::dot;
use super::residual_ratio;
use crate::cancellation;
use crate::kernels::dense::DenseError;
use crate::kernels::krylov::IterResult;
use crate::kernels::par;
use crate::kernels::simd::axpby_f64;
use crate::kernels::simd::linf_norm_f64;
use crate::kernels::vector::norm_serial as norm;

mod compress;
pub mod implicit;

/// Parameters of [`fgcrot`]. The iteration budget counts new search
/// directions. Reprojecting an existing space is allowed even with zero budget.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct GcrotOptions {
    /// Maximum number of new Arnoldi directions per cycle. Must be positive.
    pub restart: usize,
    /// Number of pairs retained across cycles and calls, capped at `n`.
    /// Zero disables both loading and saving the recycle space.
    pub recycle: usize,
    /// Reserve one direction for the accumulated correction when compressing.
    pub preserve_correction: bool,
    /// Finite, nonnegative tolerance on the original relative residual.
    pub tol: f64,
    /// Maximum total number of preconditioner applications.
    pub max_iter: usize,
}

impl Default for GcrotOptions {
    fn default() -> Self {
        Self {
            restart: 24,
            recycle: 6,
            preserve_correction: true,
            tol: 1e-10,
            max_iter: 500,
        }
    }
}

/// A portable set of solution directions. No matrix images or callbacks
/// are cached. Use [`Self::default`] for an initially empty space.
#[derive(Default, Debug, Clone, PartialEq)]
pub struct RecycleSpace {
    directions: Vec<Vec<f64>>,
}

impl RecycleSpace {
    /// Seed the next solve with known solution directions, one vector per
    /// column. The solver checks the selected vectors against the RHS size,
    /// removes dependent images and handles the operator-specific scaling.
    #[must_use]
    pub const fn from_directions(directions: Vec<Vec<f64>>) -> Self {
        Self { directions }
    }

    /// The current solution columns, suitable for checkpointing.
    #[must_use]
    pub fn directions(&self) -> &[Vec<f64>] {
        &self.directions
    }

    /// Discard all stored directions before changing problem dimension.
    pub fn clear(&mut self) {
        self.directions.clear();
    }
}

/// Outcome of a solve with valid inputs and finite arithmetic.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GcrotStop {
    /// An independent application of the original operator met the tolerance.
    Converged,
    /// No more new directions were permitted.
    IterationLimit,
    /// The last preconditioned image vanished or was numerically dependent.
    DependentDirection,
    /// A cycle increased the true residual and no further retry was available.
    /// The solver returned the preceding verified iterate.
    ResidualIncrease,
}

/// A verified solution and work counters for [`fgcrot`].
#[derive(Clone, Debug, PartialEq)]
pub struct GcrotReport {
    /// Includes the recomputed relative residual. Iterations count calls
    /// to the variable right preconditioner, including dependent attempts.
    pub solution: IterResult,
    /// Why the solve stopped.
    pub stop: GcrotStop,
    /// Original matrix-vector products, including verification and refresh.
    pub matvecs: usize,
    /// Number of projection and Arnoldi cycles, including projection-only ones.
    pub cycles: usize,
    /// Independent incoming directions after refresh under the new operator.
    pub loaded: usize,
    /// Incoming directions lost to zero or dependent images.
    pub rejected: usize,
    /// Restarts without a recycled space after breakdown or failed verification.
    pub resets: usize,
}

/// Failure to construct a reliable iterate or recycle space.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GcrotError {
    /// A selected recycle column or initial guess has the wrong length.
    Dimension,
    /// Invalid restart length or tolerance.
    Options,
    /// A selected recycle column, RHS or initial guess is nonfinite.
    NonFiniteInput,
    /// Operator output was nonfinite, incomplete or nonzero at the origin.
    Operator,
    /// Right preconditioner output was nonfinite or incomplete.
    Preconditioner,
    /// An intermediate vector, inverse direction or correction overflowed.
    Arithmetic,
    /// Failure of a dense compression step.
    Compression(DenseError),
    /// The embedding host requested cancellation.
    Cancelled,
}

impl fmt::Display for GcrotError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        let message = match self {
            | Self::Dimension => "GCROT direction or initial guess does not match the RHS",
            | Self::Options => "GCROT needs a positive restart and finite nonnegative tolerance",
            | Self::NonFiniteInput => "GCROT input contains a nonfinite value",
            | Self::Operator => {
                "GCROT operator output is incomplete, nonfinite or violates A(0) = 0"
            },
            | Self::Preconditioner => "GCROT preconditioner did not write a finite vector",
            | Self::Arithmetic => "GCROT intermediate is outside the representable range",
            | Self::Compression(error) => return write!(f, "GCROT compression failed: {error}"),
            | Self::Cancelled => "GCROT solve cancelled",
        };
        f.write_str(message)
    }
}

impl std::error::Error for GcrotError {}

impl From<cancellation::Cancelled> for GcrotError {
    fn from(_: cancellation::Cancelled) -> Self {
        Self::Cancelled
    }
}

struct Pair {
    u: Vec<f64>,
    c: Vec<f64>,
}

/// Floating-point rank criterion relative to a column before projection.
fn threshold(columns: usize) -> f64 {
    32.0 * f64::EPSILON * (columns as f64 + 1.0)
}

fn divide(
    vector: &mut [f64],
    by: f64,
) {
    for entry in vector {
        *entry /= by;
    }
}

fn finite(vector: &[f64]) -> Result<(), GcrotError> {
    if linf_norm_f64(vector).is_finite() {
        Ok(())
    } else {
        Err(GcrotError::Arithmetic)
    }
}

/// Trace the matrix cost separately from the Arnoldi budget. Poisoning the
/// destination also detects callbacks that write only part of a vector.
struct Operator<A> {
    apply: A,
    count: usize,
}

impl<A: FnMut(&[f64], &mut [f64])> Operator<A> {
    fn image(
        &mut self,
        x: &[f64],
    ) -> Result<Vec<f64>, GcrotError> {
        cancellation::checkpoint()?;
        let mut y = vec![f64::NAN; x.len()];
        if !x.is_empty() {
            (self.apply)(x, &mut y);
            self.count = self.count.saturating_add(1);
            let peak = linf_norm_f64(&y);
            if !peak.is_finite() || (peak != 0.0 && linf_norm_f64(x) == 0.0) {
                return Err(GcrotError::Operator);
            }
        }
        Ok(y)
    }

    fn direction(
        &mut self,
        mut u: Vec<f64>,
    ) -> Result<Option<Pair>, GcrotError> {
        let scale = linf_norm_f64(&u);
        if scale == 0.0 {
            return Ok(None);
        }
        // Each candidate is free up to a nonzero scalar. Equilibrate
        // before applying A and again before projecting its image.
        divide(&mut u, scale);
        let mut c = self.image(&u)?;
        let magnitude = linf_norm_f64(&c);
        if magnitude == 0.0 {
            return Ok(None);
        }
        divide(&mut c, magnitude);
        divide(&mut u, magnitude);
        finite(&u)?;
        Ok(Some(Pair { u, c }))
    }
}

/// Orthogonalize `w` against `[C,q]` in two reduction rounds. For a new
/// direction, x is the preimage and scale is -1. For a residual, x is
/// the current iterate and scale restores the original RHS units.
fn project_twice(
    w: &mut [f64],
    x: &mut [f64],
    scale: f64,
    basis: &[Pair],
    q: &[f64],
) -> Result<f64, GcrotError> {
    const TILE: usize = 2048;
    let columns = basis.len() + usize::from(!q.is_empty());
    if columns == 0 {
        return Ok(0.0);
    }
    let parallel = w.len().saturating_mul(columns) >= 262_144;
    let grain = if parallel { 2 } else { usize::MAX };
    let mut coefficients = Vec::new();
    let mut along_q = 0.0;
    for _ in 0..2 {
        cancellation::checkpoint()?;
        par::map_indexed_into(columns, grain, &mut coefficients, |i| {
            let column = if i < basis.len() {
                basis[i].c.as_slice()
            } else {
                q
            };
            dot(column, w)
        });
        if !q.is_empty() {
            along_q += coefficients[basis.len()];
        }
        par::for_chunks_mut(w, TILE, grain, |block, out| {
            let start = block * TILE;
            let end = start + out.len();
            for (pair, &weight) in basis.iter().zip(&coefficients) {
                axpy(-weight, &pair.c[start..end], out);
            }
            if !q.is_empty() {
                axpy(-coefficients[basis.len()], &q[start..end], out);
            }
        });
        // Only C has a known preimage. Never carry the q coefficient
        // into the preimage correction.
        if !basis.is_empty() {
            par::for_chunks_mut(x, TILE, grain, |block, out| {
                let start = block * TILE;
                let end = start + out.len();
                for (pair, &weight) in basis.iter().zip(&coefficients) {
                    correct(out, &pair.u[start..end], scale, weight);
                }
            });
        }
    }
    finite(x)?;
    finite(w)?;
    Ok(along_q)
}

impl Pair {
    fn project(
        &mut self,
        basis: &[Self],
        q: &[f64],
    ) -> Result<Option<(f64, f64)>, GcrotError> {
        let before = norm(&self.c);
        let a = project_twice(&mut self.c, &mut self.u, -1.0, basis, q)?;
        let d = norm(&self.c);
        let rho = a.hypot(d);
        if !rho.is_finite() {
            return Err(GcrotError::Arithmetic);
        }
        if rho <= threshold(basis.len()) * before {
            return Ok(None);
        }
        divide(&mut self.u, rho);
        finite(&self.u)?;
        if d > 0.0 {
            divide(&mut self.c, d);
        }
        Ok(Some((a / rho, d / rho)))
    }
}

/// Keep residuals around unit scale for the rotation recurrence. The
/// exact stopping policy is shared with the existing Krylov kernels.
struct Residual {
    vector: Vec<f64>,
    scale: f64,
    ratio: f64,
}

impl Residual {
    fn new(
        b: &[f64],
        mut image: Vec<f64>,
    ) -> Result<Self, GcrotError> {
        let ratio = residual_ratio(b, &image).ok_or(GcrotError::Operator)?;
        let peak = linf_norm_f64(b).max(linf_norm_f64(&image));
        let overflow = b.iter().zip(&image).any(|(b, ax)| !(b - ax).is_finite());
        for (ax, &rhs) in image.iter_mut().zip(b) {
            let r = rhs - *ax;
            *ax = if !overflow {
                r
            } else if r.is_finite() {
                r / peak
            } else {
                rhs / peak - *ax / peak
            };
        }
        let scale = if overflow {
            peak
        } else {
            let magnitude = linf_norm_f64(&image);
            if magnitude > 0.0 {
                divide(&mut image, magnitude);
            }
            magnitude
        };
        Ok(Self {
            vector: image,
            scale,
            ratio,
        })
    }
}

fn correct(
    x: &mut [f64],
    u: &[f64],
    scale: f64,
    weight: f64,
) {
    let factor = scale * weight;
    if factor.is_normal() {
        axpy(factor, u, x);
    } else if weight != 0.0 {
        // A tiny scale * weight may underflow before multiplication by
        // a large inverse direction. Multiply the extremes first instead.
        for (value, &direction) in x.iter_mut().zip(u) {
            let mut terms = [scale, weight, direction];
            terms.sort_unstable_by(|a, b| a.abs().total_cmp(&b.abs()));
            let [small, middle, large] = terms;
            let product = small * large;
            *value = if product.is_finite() {
                product.mul_add(middle, *value)
            } else {
                (small * middle).mul_add(large, *value)
            };
        }
    }
}

/// A cycle can end on a small Arnoldi residual without satisfying the
/// original problem. Only the outer loop accepts convergence.
struct Cycle<'a, A, M> {
    op: &'a mut Operator<A>,
    precondition: &'a mut M,
    options: &'a GcrotOptions,
    steps: &'a mut usize,
    basis: &'a mut Vec<Pair>,
}

impl<A, M> Cycle<'_, A, M>
where
    A: FnMut(&[f64], &mut [f64]),
    M: FnMut(&[f64], &mut [f64]),
{
    /// Returns true on a rank-deficient search direction.
    fn advance(
        &mut self,
        r: &mut Residual,
        x: &mut [f64],
    ) -> Result<bool, GcrotError> {
        let start = norm(&r.vector);
        project_twice(&mut r.vector, x, r.scale, self.basis, &[])?;
        let mut beta = norm(&r.vector);
        let ratio = r.ratio;
        let tolerance = self.options.tol;
        let small = |beta: f64, columns: usize| {
            beta <= threshold(columns) * start || ratio * (beta / start) <= tolerance
        };
        if small(beta, self.basis.len())
            || self.basis.len() == x.len()
            || *self.steps == self.options.max_iter
        {
            return Ok(false);
        }

        let q = &mut r.vector;
        divide(q, beta);
        let mut v = q.clone();
        let limit = self
            .options
            .restart
            .min(self.options.max_iter - *self.steps)
            .min(x.len() - self.basis.len());
        for _ in 0..limit {
            cancellation::checkpoint()?;
            let mut z = vec![f64::NAN; x.len()];
            (self.precondition)(&v, &mut z);
            *self.steps += 1;
            finite(&z).map_err(|_| GcrotError::Preconditioner)?;
            let Some(mut pair) = self.op.direction(z)? else {
                return Ok(true);
            };
            let Some((cos, sin)) = pair.project(self.basis, q)? else {
                return Ok(true);
            };
            // The orthogonal tail currently occupies pair.c. Save it as
            // the next Arnoldi vector before applying the Givens rotation.
            v.copy_from_slice(&pair.c);
            axpby_f64(cos, q, sin, &mut pair.c);
            axpby_f64(-cos, &v, sin, q);
            correct(x, &pair.u, r.scale, beta * cos);
            finite(x)?;
            self.basis.push(pair);
            beta *= sin;
            if sin <= threshold(self.basis.len()) || small(beta, self.basis.len()) {
                break;
            }
        }
        Ok(false)
    }
}

/// Solve `A x = b` by flexible GCROT and update a bounded recycle space.
///
/// Each callback must overwrite all entries of its destination with finite
/// values. The operator must remain fixed and linear within the solve.
/// `precondition(v, z)` may vary at each call and should approximate a
/// solution of `A z = v`. Use [`crate::kernels::krylov::identity_precond`]
/// to run without preconditioning.
///
/// At most the first `min(recycle, b.len())` incoming vectors are used.
/// With no new iteration budget a projection-only solve is possible.
/// Zero RHS is solved with a verified zero vector when the initial guess
/// is insufficient. Empty systems require no callbacks.
///
/// Each cycle and each estimated convergence is checked by reapplying `A`.
/// If projection alone predicts convergence incorrectly or a recycled cycle
/// increases the residual, discard its basis and restart with the better
/// verified iterate. A dependent image also stops a cycle. The returned
/// [`GcrotReport::stop`] distinguishes budget exhaustion and breakdown from
/// convergence. The basis is updated even for ordinary nonconvergence.
///
/// # Errors
/// Returns [`GcrotError`] for invalid parameters or vectors, invalid callbacks,
/// cancellation, failed compression or unrepresentable arithmetic (including
/// inverse directions too large for `f64`). Leaves `space` intact on error.
pub fn fgcrot<A, M>(
    apply: A,
    mut precondition: M,
    b: &[f64],
    x0: Option<&[f64]>,
    options: &GcrotOptions,
    space: &mut RecycleSpace,
) -> Result<GcrotReport, GcrotError>
where
    A: FnMut(&[f64], &mut [f64]),
    M: FnMut(&[f64], &mut [f64]),
{
    cancellation::checkpoint()?;
    if options.restart == 0 || !options.tol.is_finite() || options.tol < 0.0 {
        return Err(GcrotError::Options);
    }
    let keep = options.recycle.min(b.len());
    let incoming = space.directions.iter().take(keep);
    for column in incoming.clone().map(Vec::as_slice).chain(x0) {
        if column.len() != b.len() {
            return Err(GcrotError::Dimension);
        }
        finite(column).map_err(|_| GcrotError::NonFiniteInput)?;
    }
    finite(b).map_err(|_| GcrotError::NonFiniteInput)?;

    let mut op = Operator { apply, count: 0 };
    let mut x = x0.map_or_else(|| vec![0.0; b.len()], <[f64]>::to_vec);
    let mut r = Residual::new(b, op.image(&x)?)?;
    if r.ratio > options.tol && linf_norm_f64(b) == 0.0 {
        x.fill(0.0);
        r = Residual::new(b, op.image(&x)?)?;
    }
    let mut report = GcrotReport {
        solution: IterResult {
            x,
            residual: r.ratio,
            iterations: 0,
            converged: r.ratio <= options.tol,
        },
        stop: GcrotStop::Converged,
        matvecs: op.count,
        cycles: 0,
        loaded: 0,
        rejected: 0,
        resets: 0,
    };
    if report.solution.converged {
        cancellation::checkpoint()?;
        space.directions.truncate(keep);
        return Ok(report);
    }

    let mut basis = Vec::new();
    for direction in incoming {
        cancellation::checkpoint()?;
        if let Some(mut pair) = op.direction(direction.clone())?
            && pair.project(&basis, &[])?.is_some()
        {
            basis.push(pair);
            report.loaded += 1;
        } else {
            report.rejected += 1;
        }
    }

    let mut seed = (options.preserve_correction && keep > 0).then(|| r.vector.clone());
    let solution = &mut report.solution;
    report.stop = loop {
        if basis.is_empty() && solution.iterations == options.max_iter {
            break GcrotStop::IterationLimit;
        }
        report.cycles = report.cycles.saturating_add(1);
        let recycled = !basis.is_empty();
        let previous = solution.iterations;
        let mut candidate = solution.x.clone();
        let dependent = Cycle {
            op: &mut op,
            precondition: &mut precondition,
            options,
            steps: &mut solution.iterations,
            basis: &mut basis,
        }
        .advance(&mut r, &mut candidate)?;
        let checked = Residual::new(b, op.image(&candidate)?)?;
        let worse = checked.ratio > solution.residual;
        if !worse {
            solution.x = candidate;
            solution.residual = checked.ratio;
            solution.converged = checked.ratio <= options.tol;
            r = checked;
        }
        // Never repeat a projection-only cycle indefinitely. Replacing
        // stale directions also lets a valid unprojected search proceed
        // when a changed matrix makes the augmented search dependent.
        if recycled
            && !solution.converged
            && (worse || dependent || previous == solution.iterations)
            && solution.iterations < options.max_iter
        {
            if worse {
                r = Residual::new(b, op.image(&solution.x)?)?;
            }
            basis.clear();
            report.resets = report.resets.saturating_add(1);
            if let Some(initial) = &mut seed {
                initial.clone_from(&r.vector);
            }
            continue;
        }
        if worse {
            basis.clear();
            break GcrotStop::ResidualIncrease;
        }
        compress::truncate(&mut basis, keep, seed.as_deref())?;
        if solution.converged {
            break GcrotStop::Converged;
        }
        if dependent {
            break GcrotStop::DependentDirection;
        }
        if solution.iterations == options.max_iter {
            break GcrotStop::IterationLimit;
        }
    };
    cancellation::checkpoint()?;
    report.matvecs = op.count;
    space.directions = basis.into_iter().map(|pair| pair.u).collect();
    Ok(report)
}
