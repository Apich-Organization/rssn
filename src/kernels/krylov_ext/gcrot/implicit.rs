//! Mixed implicit derivatives by homogeneous lifting and recycled solves.
//!
//! Let `F(y₀,x₀)=0` and suppose `J = ∂F/∂y(y₀,x₀)` is invertible and `F`
//! is smooth through the requested order in a neighborhood of this point.
//! Write `x(t), y(t)` as multivariate Taylor series, with coefficients
//! divided by multi-index factorials. When `|α|=d>0`,
//!
//! ```text
//! [t^α] F(y,x) = J y_α + [t^α] F(y_<d,x).
//! ```
//!
//! Every nonlinear occurrence of `y_α` together with a positive-degree
//! factor would have degree greater than `d`. Thus the whole degree-d
//! right-hand side is available from one Taylor sweep. Different indices
//! at this degree never affect each other. The same Jacobian applies at
//! every degree, even for nonlinear input paths and mixed partials.
//!
//! The implementation solves in increasing total degree, sharing an image
//! subspace across right-hand sides. A [`Linearization`] frozen at the
//! base point applies both `J` and its transpose by substitution on the
//! live derivative circuit. The two directions have separate recycle spaces.
//! No Jacobian or higher derivative tensor is assembled. Linearization and
//! mixed Taylor evaluation use the same branch rules,
//! including rejection of selected opaque operations without invoking
//! them. Each full evaluation uses the complete rectangular coefficient
//! layout, so even provisional higher terms must fit the floating-point
//! range.
//!
//! Nonsingularity and the existence of the local branch are caller
//! assumptions. Small equation residuals alone cannot establish either
//! one or bound the errors in `y` when `J` is ill-conditioned. The method
//! computes finite Taylor coefficients, with no convergence-radius claim.

use std::fmt;

use super::GcrotError;
use super::GcrotOptions;
use super::GcrotStop;
use super::RecycleSpace;
use super::fgcrot;
use crate::backend::tape::Linearization;
use crate::backend::tape::Tape;
use crate::backend::tape::TaylorError;
use crate::backend::tape::TaylorPlan;

/// Solver controls for [`implicit_taylor`] and [`implicit_taylor_vjp`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ImplicitOptions {
    /// Per-right-hand-side GCROT controls, with `tol` in `[0,1)`.
    pub linear: GcrotOptions,
    /// Absolute tolerance on each equation coefficient, including the base
    /// residual. Must be finite and nonnegative.
    pub absolute: f64,
    /// Relative tolerance in `[0,1)` on the infinity norm for solved terms,
    /// scaled by the initial RHS norm of this particular coefficient.
    pub relative: f64,
    /// Additional correction solves permitted per coefficient if reevaluating
    /// the equation yields an excessive residual after a converged linear solve.
    pub refinements: usize,
}

impl Default for ImplicitOptions {
    fn default() -> Self {
        Self {
            linear: GcrotOptions::default(),
            absolute: 1e-12,
            relative: 1e-9,
            refinements: 2,
        }
    }
}

/// Work and verification information for one mixed coefficient.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct ImplicitCoefficient {
    /// Infinity norm of the equation coefficient before solving this degree.
    /// For the primal constant this is the supplied point's residual.
    pub initial: f64,
    /// Infinity norm of the same coefficient from the final full equation.
    pub residual: f64,
    /// Linear solves, including refinement. A zero RHS costs no solve.
    pub solves: usize,
    /// Total number of preconditioner applications.
    pub iterations: usize,
    /// Total Jacobian actions, including recycle-space refresh and checks.
    pub actions: usize,
    /// Largest recomputed Euclidean relative residual across these solves.
    /// Zero if the equation coefficient required no linear solve.
    pub linear_residual: f64,
}

/// Coefficient blocks and diagnostics for a completed implicit lift.
#[derive(Clone, Debug, PartialEq)]
pub struct ImplicitJet {
    /// One block per unknown, including the supplied constant term.
    pub y: Vec<f64>,
    /// Per-index diagnostics in [`TaylorPlan`] order, starting at index zero.
    pub coefficients: Vec<ImplicitCoefficient>,
    /// Full mixed Taylor evaluations, excluding directional Jacobian actions.
    pub sweeps: usize,
}

/// Implicit branch and its weighted derivatives in the Taylor algebra.
#[derive(Clone, Debug, PartialEq)]
pub struct ImplicitVjp {
    /// Verified coefficients of the primal branch.
    pub primal: ImplicitJet,
    /// One block per equation for the multiplier `λ`.
    pub lambda: Vec<f64>,
    /// One block per known input for `-J_x(t)ᵀ λ(t)`.
    pub gradient: Vec<f64>,
    /// Final coefficient blocks of `J_y(t)ᵀ λ(t) - W(t)`.
    pub residual: Vec<f64>,
    /// Adjoint solve diagnostics by mixed index, including degree zero.
    pub coefficients: Vec<ImplicitCoefficient>,
    /// Full mixed adjoint evaluations, excluding cached transpose actions.
    pub sweeps: usize,
}

/// Failure to lift a point through all requested orders.
#[derive(Clone, Debug, PartialEq)]
pub enum ImplicitError {
    /// Inconsistent arities, coefficient layout or parameter count.
    Shape,
    /// Invalid tolerance or restart length.
    Options,
    /// Representable workspace size or allocation was exceeded.
    Workspace,
    /// Taylor layout or equation evaluation failed.
    Taylor(TaylorError),
    /// Applying the cached derivative circuit failed during a linear solve.
    Jacobian {
        /// Coefficient requested.
        index: usize,
        /// Original interpreter failure.
        source: TaylorError,
    },
    /// A linear solve reported a callback, arithmetic or solver failure.
    Linear {
        /// Coefficient requested.
        index: usize,
        /// Original solver failure.
        source: GcrotError,
    },
    /// A finite candidate missed the linear tolerance.
    Unconverged {
        /// Coefficient requested.
        index: usize,
        /// Linear termination reason.
        stop: GcrotStop,
        /// Recomputed relative 2-norm of the linear residual.
        residual: f64,
    },
    /// A correction overflowed the solution coefficient at this index.
    Overflow(usize),
    /// The base point or an equation coefficient missed its tolerance.
    Residual {
        /// Coefficient checked, with zero denoting the constant term.
        index: usize,
        /// Initial infinity norm of this equation coefficient.
        initial: f64,
        /// Recomputed infinity norm after the solve.
        residual: f64,
    },
    /// Failure in the adjoint equations after successful primal verification.
    Adjoint(Box<Self>),
    /// The host requested cancellation.
    Cancelled,
}

impl fmt::Display for ImplicitError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        match self {
            | Self::Shape => f.write_str("implicit Taylor system or coefficient shape mismatch"),
            | Self::Options => f.write_str("invalid implicit Taylor tolerance or restart"),
            | Self::Workspace => f.write_str("cannot allocate implicit Taylor workspace"),
            | Self::Taylor(source) => write!(f, "implicit Taylor evaluation failed ({source})"),
            | Self::Jacobian { index, source } => {
                write!(
                    f,
                    "Jacobian action for coefficient {index} failed ({source})"
                )
            },
            | Self::Linear { index, source } => {
                write!(f, "linear solve for coefficient {index} failed ({source})")
            },
            | Self::Unconverged {
                index,
                stop,
                residual,
            } => {
                write!(
                    f,
                    "linear solve for coefficient {index} stopped at residual {residual} ({stop:?})"
                )
            },
            | Self::Overflow(index) => write!(f, "correction overflow at coefficient {index}"),
            | Self::Residual {
                index,
                initial,
                residual,
            } => {
                write!(
                    f,
                    "equation coefficient {index} has residual {residual} from initial norm {initial}"
                )
            },
            | Self::Adjoint(source) => write!(f, "implicit adjoint failed ({source})"),
            | Self::Cancelled => f.write_str("implicit Taylor solve cancelled"),
        }
    }
}

impl std::error::Error for ImplicitError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            | Self::Taylor(error) | Self::Jacobian { source: error, .. } => Some(error),
            | Self::Linear { source, .. } => Some(source),
            | Self::Adjoint(source) => Some(source.as_ref()),
            | _ => None,
        }
    }
}

impl From<TaylorError> for ImplicitError {
    fn from(error: TaylorError) -> Self {
        match error {
            | TaylorError::Cancelled => Self::Cancelled,
            | _ => Self::Taylor(error),
        }
    }
}

impl ImplicitError {
    fn adjoint(self) -> Self {
        match self {
            | Self::Cancelled => Self::Cancelled,
            | _ => Self::Adjoint(Box::new(self)),
        }
    }
}

fn workspace<T: Default + Clone>(size: usize) -> Result<Vec<T>, ImplicitError> {
    let mut buffer = Vec::new();
    buffer
        .try_reserve_exact(size)
        .map_err(|_| ImplicitError::Workspace)?;
    buffer.resize(size, T::default());
    Ok(buffer)
}

fn coefficient_norm(
    values: &[f64],
    width: usize,
    index: usize,
) -> f64 {
    values
        .chunks_exact(width)
        .map(|row| row[index].abs())
        .fold(0.0, f64::max)
}

struct Lift<'a> {
    tape: &'a Tape,
    plan: &'a TaylorPlan,
    params: &'a [f64],
    options: &'a ImplicitOptions,
    inputs: Vec<f64>,
    split: usize,
    linearization: Option<Linearization>,
    buffer: Vec<f64>,
    scratch: Vec<f64>,
    weights: Option<&'a [f64]>,
    lambda: Vec<f64>,
    space: RecycleSpace,
    coefficients: Vec<ImplicitCoefficient>,
    sweeps: usize,
}

impl Lift<'_> {
    fn evaluate(&mut self) -> Result<Vec<f64>, ImplicitError> {
        self.sweeps = self.sweeps.saturating_add(1);
        let Some(weights) = self.weights else {
            return Ok(self
                .tape
                .taylor_values(self.plan, &self.inputs, self.params)?);
        };
        // Keep the x portion in the same vector until the last sweep.
        // Only the y prefix participates in correction and verification.
        let mut values = self
            .tape
            .taylor_vjp(self.plan, &self.inputs, self.params, &self.lambda)?
            .gradient;
        for (entry, &weight) in values.iter_mut().zip(weights) {
            *entry -= weight;
            if !entry.is_finite() {
                return Err(ImplicitError::Taylor(TaylorError::NonFinite));
            }
        }
        Ok(values)
    }

    fn satisfied(
        &self,
        index: usize,
    ) -> bool {
        let norms = self.coefficients[index];
        norms.residual <= self.options.absolute
            || ((index != 0 || self.weights.is_some())
                && norms.initial > 0.0
                && self.options.relative > 0.0
                && norms.residual / norms.initial <= self.options.relative)
    }

    fn verify(
        &mut self,
        values: &[f64],
        index: usize,
    ) -> Result<(), ImplicitError> {
        self.coefficients[index].residual = coefficient_norm(values, self.plan.width(), index);
        if self.satisfied(index) {
            return Ok(());
        }
        let norms = self.coefficients[index];
        Err(ImplicitError::Residual {
            index,
            initial: norms.initial,
            residual: norms.residual,
        })
    }

    fn correct<M: FnMut(&[f64], &mut [f64])>(
        &mut self,
        index: usize,
        values: &[f64],
        precondition: &mut M,
    ) -> Result<(), ImplicitError> {
        let width = self.plan.width();
        let rhs: Vec<_> = values.chunks_exact(width).map(|row| -row[index]).collect();
        let transpose = self.weights.is_some();
        let linear = match &mut self.linearization {
            | Some(linear) => linear,
            | slot @ None => {
                self.buffer = workspace(self.tape.inputs)?;
                for (value, block) in self.buffer.iter_mut().zip(self.inputs.chunks_exact(width)) {
                    *value = block[0];
                }
                let linear = self.tape.linearize_at(&self.buffer, self.params)?;
                self.buffer.fill(0.0);
                slot.insert(linear)
            },
        };
        let buffer = &mut self.buffer;
        let scratch = &mut self.scratch;
        let mut failure = None;
        let result = fgcrot(
            |direction, out| {
                let action = if transpose {
                    linear.vjp(direction, buffer, scratch).map(|()| {
                        out.copy_from_slice(&buffer[..direction.len()]);
                    })
                } else {
                    // The known-input tangents remain zero throughout
                    // the primal phase. No primal solve follows a VJP.
                    buffer[..direction.len()].copy_from_slice(direction);
                    linear.jvp(buffer, out, scratch)
                };
                if let Err(error) = action {
                    failure = Some(error);
                    out.fill(f64::NAN);
                }
            },
            precondition,
            &rhs,
            None,
            &self.options.linear,
            &mut self.space,
        );
        if let Some(source) = failure {
            return Err(match source {
                | TaylorError::Cancelled => ImplicitError::Cancelled,
                | _ => ImplicitError::Jacobian { index, source },
            });
        }
        let report = result.map_err(|source| {
            match source {
                | GcrotError::Cancelled => ImplicitError::Cancelled,
                | _ => ImplicitError::Linear { index, source },
            }
        })?;
        let linear = report.solution;
        if !linear.converged {
            return Err(ImplicitError::Unconverged {
                index,
                stop: report.stop,
                residual: linear.residual,
            });
        }
        let unknowns = if transpose {
            &mut self.lambda
        } else {
            &mut self.inputs
        };
        for (row, delta) in unknowns.chunks_exact_mut(width).zip(linear.x) {
            row[index] += delta;
            if !row[index].is_finite() {
                return Err(ImplicitError::Overflow(index));
            }
        }
        let record = &mut self.coefficients[index];
        record.solves = record.solves.saturating_add(1);
        record.iterations = record.iterations.saturating_add(linear.iterations);
        record.actions = record.actions.saturating_add(report.matvecs);
        record.linear_residual = record.linear_residual.max(linear.residual);
        Ok(())
    }
}

impl<'a> Lift<'a> {
    fn new(
        tape: &'a Tape,
        plan: &'a TaylorPlan,
        y0: &[f64],
        x: &[f64],
        params: &'a [f64],
        options: &'a ImplicitOptions,
    ) -> Result<Self, ImplicitError> {
        let width = plan.width();
        if y0.is_empty()
            || tape.outputs.len() != y0.len()
            || tape
                .inputs
                .checked_sub(y0.len())
                .and_then(|n| n.checked_mul(width))
                != Some(x.len())
            || tape.params != params.len()
        {
            return Err(ImplicitError::Shape);
        }
        if options.linear.restart == 0
            || !(0.0..1.0).contains(&options.linear.tol)
            || !options.absolute.is_finite()
            || options.absolute < 0.0
            || !(0.0..1.0).contains(&options.relative)
        {
            return Err(ImplicitError::Options);
        }
        crate::cancellation::checkpoint().map_err(|_| ImplicitError::Cancelled)?;
        let count = tape
            .inputs
            .checked_mul(width)
            .ok_or(ImplicitError::Workspace)?;
        let split = count - x.len();
        let mut inputs = workspace(count)?;
        inputs[split..].copy_from_slice(x);
        for (row, &value) in inputs.chunks_exact_mut(width).zip(y0) {
            row[0] = value;
        }
        Ok(Self {
            tape,
            plan,
            params,
            options,
            inputs,
            split,
            linearization: None,
            buffer: Vec::new(),
            scratch: Vec::new(),
            weights: None,
            lambda: Vec::new(),
            space: RecycleSpace::default(),
            coefficients: workspace(width)?,
            sweeps: 0,
        })
    }

    fn solve<M: FnMut(&[f64], &mut [f64])>(
        &mut self,
        mut precondition: M,
    ) -> Result<Vec<f64>, ImplicitError> {
        let width = self.plan.width();
        let mut values = self.evaluate()?;
        let first = usize::from(self.weights.is_none());
        if first == 1 {
            self.coefficients[0].initial = coefficient_norm(&values[..self.split], width, 0);
            self.verify(&values[..self.split], 0)?;
        }

        // The rectangular layout is not sorted by degree. Use index as the
        // secondary key to fix the recycle history independently of scheduling.
        let mut ordered = workspace(width - first)?;
        for (slot, index) in ordered.iter_mut().zip(first..width) {
            *slot = (
                self.plan.total_degree(index).ok_or(ImplicitError::Shape)?,
                index,
            );
        }
        ordered.sort_unstable();
        for group in ordered.chunk_by(|a, b| a.0 == b.0) {
            crate::cancellation::checkpoint().map_err(|_| ImplicitError::Cancelled)?;
            for &(_, index) in group {
                self.coefficients[index].initial =
                    coefficient_norm(&values[..self.split], width, index);
            }
            for attempt in 0..=self.options.refinements {
                let mut changed = false;
                for &(_, index) in group {
                    if (attempt == 0 && self.coefficients[index].initial == 0.0)
                        || (attempt > 0 && self.satisfied(index))
                    {
                        continue;
                    }
                    self.correct(index, &values[..self.split], &mut precondition)?;
                    changed = true;
                }
                if changed {
                    values = self.evaluate()?;
                }
                let mut accepted = true;
                for &(_, index) in group {
                    if let Err(error) = self.verify(&values[..self.split], index) {
                        if attempt == self.options.refinements {
                            return Err(error);
                        }
                        accepted = false;
                    }
                }
                if accepted {
                    break;
                }
            }
        }

        // The latest evaluation includes the entire final input. This also
        // checks degrees solved before any later coefficient was populated.
        for index in 0..width {
            self.verify(&values[..self.split], index)?;
        }
        crate::cancellation::checkpoint().map_err(|_| ImplicitError::Cancelled)?;
        Ok(values)
    }

    fn finish(mut self) -> ImplicitJet {
        self.inputs.truncate(self.split);
        self.inputs.shrink_to_fit();
        ImplicitJet {
            y: self.inputs,
            coefficients: self.coefficients,
            sweeps: self.sweeps,
        }
    }
}

/// Compute the Taylor coefficients of the local branch `F(y(t), x(t)) = 0`.
///
/// `tape` takes all `y` components first and then all `x` components. Its
/// output count must equal the positive length of `y0`. `x` is a sequence
/// of complete [`TaylorPlan`] blocks including constants, and `params` are
/// fixed tape parameters. `precondition` has the same contract as for
/// [`fgcrot`]. It may maintain state across coefficients.
///
/// The constant point must satisfy `||F(y₀,x₀)||∞ <= absolute`. It is
/// retained unchanged. For each nonconstant index the full equation is
/// checked after solving the degree and again at the end, requiring
/// `||F_α||∞ <= max(absolute, relative * ||F_α(y_<d,x)||∞)`. The last
/// sweep at one degree is reused for the next right-hand side. With no
/// Taylor axes only the constant point is checked.
///
/// The caller must supply a smooth branch and nonsingular `∂F/∂y`. Even a
/// singular problem can pass every residual check, for instance when all
/// right-hand sides vanish. The diagnostics measure numerical residuals
/// and provide no uniqueness or forward-error guarantee.
///
/// # Example
///
/// Expand `y² = 4 + t + 2u` about the positive root. The `tu` coefficient
/// is `-1/16`.
///
/// ```
/// use rssn::backend::tape::Inst;
/// use rssn::backend::tape::Tape;
/// use rssn::backend::tape::TaylorPlan;
/// use rssn::kernels::krylov::identity_precond;
/// use rssn::kernels::krylov_ext::ImplicitOptions;
/// use rssn::kernels::krylov_ext::implicit_taylor;
/// let equation = Tape {
///     insts: vec![
///         Inst::Input(0),
///         Inst::Input(1),
///         Inst::PowI(0, 2),
///         Inst::Sub(2, 1),
///     ],
///     inputs: 2,
///     outputs: vec![3],
///     ..Tape::default()
/// };
/// let plan = TaylorPlan::new(&[1, 1], 4)?;
/// let jet = implicit_taylor(
///     &equation,
///     &plan,
///     &[2.0],
///     &[4.0, 1.0, 2.0, 0.0],
///     &[],
///     &ImplicitOptions::default(),
///     identity_precond,
/// )?;
/// assert!((jet.y[3] + 0.0625).abs() < 1e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
/// Returns [`ImplicitError`] on invalid shape or options, Taylor evaluation
/// failure, failed linear solve, excessive equation residual, overflow or
/// cancellation. No partial coefficient blocks are returned.
pub fn implicit_taylor<M: FnMut(&[f64], &mut [f64])>(
    tape: &Tape,
    plan: &TaylorPlan,
    y0: &[f64],
    x: &[f64],
    params: &[f64],
    options: &ImplicitOptions,
    precondition: M,
) -> Result<ImplicitJet, ImplicitError> {
    let mut lift = Lift::new(tape, plan, y0, x, params, options)?;
    lift.solve(precondition)?;
    Ok(lift.finish())
}

/// Solve an implicit branch and pull back an arbitrary Taylor cotangent.
///
/// Inputs follow [`implicit_taylor`]. Supply one complete `weights` block
/// per unknown. The two callbacks approximate solves with the base Jacobian
/// `J_y(0)` and its transpose, respectively. Their Krylov spaces are separate,
/// and they share a single cached derivative circuit.
///
/// After recomputing and checking the full primal branch, solve
/// `J_y(t)ᵀ λ(t) = weights(t)` over the Taylor algebra. At degree `d`
/// the terms involving `λ_d` are exactly `J_y(0)ᵀ λ_d`. A single mixed
/// [`Tape::taylor_vjp`] evaluation provides all lower-order contributions
/// for the next degree, and the final pass gives both the residual and
/// the pullback `-J_x(t)ᵀ λ(t)`. The relative tolerance applies also to the
/// constant adjoint equation. With no Taylor axes this is an ordinary VJP.
///
/// The pullback contracts at each formal point `t`. Its coefficients are
/// normalized Taylor coefficients of the weighted implicit gradient.
/// Transposing the map between flattened arrays of coefficients would
/// require a different pairing. As for [`implicit_taylor`], smoothness
/// and a nonsingular base Jacobian are assumptions. The adjoint requires
/// one further derivative order of `F`.
///
/// # Example
///
/// For `y² = 4 + t` and unit weight the pullback is `1 / (2 y(t))`.
///
/// ```
/// use rssn::backend::tape::Inst;
/// use rssn::backend::tape::Tape;
/// use rssn::backend::tape::TaylorPlan;
/// use rssn::kernels::krylov::identity_precond;
/// use rssn::kernels::krylov_ext::ImplicitOptions;
/// use rssn::kernels::krylov_ext::implicit_taylor_vjp;
/// let equation = Tape {
///     insts: vec![
///         Inst::Input(0),
///         Inst::Input(1),
///         Inst::PowI(0, 2),
///         Inst::Sub(2, 1),
///     ],
///     inputs: 2,
///     outputs: vec![3],
///     ..Tape::default()
/// };
/// let plan = TaylorPlan::new(&[1], 2)?;
/// let pullback = implicit_taylor_vjp(
///     &equation,
///     &plan,
///     &[2.0],
///     &[4.0, 1.0],
///     &[],
///     &[1.0, 0.0],
///     &ImplicitOptions::default(),
///     identity_precond,
///     identity_precond,
/// )?;
/// assert!((pullback.gradient[0] - 0.25).abs() < 1e-12);
/// assert!((pullback.gradient[1] + 0.03125).abs() < 1e-12);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
/// As for [`implicit_taylor`]. Rejects incorrect weight dimensions or
/// nonfinite entries. Adjoint failures after primal verification are
/// wrapped in [`ImplicitError::Adjoint`], except for cancellation.
#[allow(
    clippy::too_many_arguments,
    reason = "The primal argument order is preserved and the independent weight and transpose preconditioner are explicit"
)]
pub fn implicit_taylor_vjp<M, N>(
    tape: &Tape,
    plan: &TaylorPlan,
    y0: &[f64],
    x: &[f64],
    params: &[f64],
    weights: &[f64],
    options: &ImplicitOptions,
    precondition: M,
    transpose_precondition: N,
) -> Result<ImplicitVjp, ImplicitError>
where
    M: FnMut(&[f64], &mut [f64]),
    N: FnMut(&[f64], &mut [f64]),
{
    if y0.len().checked_mul(plan.width()) != Some(weights.len()) {
        return Err(ImplicitError::Shape);
    }
    if !weights.iter().all(|w| w.is_finite()) {
        return Err(ImplicitError::Taylor(TaylorError::NonFinite));
    }

    let mut lift = Lift::new(tape, plan, y0, x, params, options)?;
    lift.solve(precondition)?;

    // The verified y coefficients are now immutable. The transpose
    // equation has a different image space and includes degree zero.
    lift.weights = Some(weights);
    lift.space.clear();
    lift.lambda = workspace(lift.split).map_err(ImplicitError::adjoint)?;
    let adjoint_coefficients = workspace(plan.width()).map_err(ImplicitError::adjoint)?;
    let primal_coefficients = std::mem::replace(&mut lift.coefficients, adjoint_coefficients);
    let primal_sweeps = std::mem::take(&mut lift.sweeps);
    let mut residual = lift
        .solve(transpose_precondition)
        .map_err(ImplicitError::adjoint)?;
    let mut gradient = residual.split_off(lift.split);
    residual.shrink_to_fit();
    for entry in &mut gradient {
        *entry = -*entry;
    }
    let lambda = std::mem::take(&mut lift.lambda);
    let coefficients = std::mem::replace(&mut lift.coefficients, primal_coefficients);
    let sweeps = std::mem::replace(&mut lift.sweeps, primal_sweeps);
    Ok(ImplicitVjp {
        primal: lift.finish(),
        lambda,
        gradient,
        residual,
        coefficients,
        sweeps,
    })
}
