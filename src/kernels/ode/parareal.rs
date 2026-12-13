//! Time-parallel iteration for smooth nonstiff initial-value problems.
//!
//! Given a monotone mesh, let `F_i` be adaptive [midpoint extrapolation]
//! (restarted at each interface) and `G_i` a cheap fixed-step RK4 solve.
//! The multiple-shooting equations are `U_0 = y0`, `U_{i+1} = F_i(U_i)`.
//! Starting with a serial coarse prediction, Parareal computes all independent
//! fine endpoints in parallel and applies the triangular correction
//!
//! ```text
//! U_{i+1}^{k+1} = F_i(U_i^k) + [G_i(U_i^{k+1}) - G_i(U_i^k)].
//! ```
//!
//! The coarse difference is formed in double-double arithmetic. Unchanged
//! inputs bypass the difference altogether. Thus a contiguous exact prefix
//! grows by at least one slice per sweep; locked slices never run again.
//! Fine and coarse values for unchanged inputs are reused by bit identity.
//! The last interface is always taken directly from the last fine solve.
//!
//! [`Convergence::Exact`] reproduces the serial **composition** of the fine
//! slice solvers, which can differ from one uninterrupted adaptive solve.
//! In this mode at most `N` sweeps are necessary for `N` slices. To stop
//! sooner [`Convergence::Transport`] requires a supplied Lipschitz bound on
//! each fine map. For infinity-norm defects `r_i = ||F_i(U_i) - U_{i+1}||`
//! and gain bound `L`, the distance to the serial composition satisfies
//!
//! ```text
//! e_0 = 0,     e_{i+1} ≤ L e_i + r_i.
//! ```
//!
//! The stopping test uses this recurrence over the **evaluated** trajectory,
//! including propagation across the last slice with zero endpoint defect.
//! No tolerance test uses differences between successive iterates. This
//! estimate is conditional on the supplied gain and excludes discretization
//! error. An ODE flow bound need not hold for its adaptive numerical map.
//!
//! Optional [`SecantOptions`] add a low-rank approximation of the change in
//! `D_i = F_i - G_i` to the triangular update. For recent input differences
//! `S` and corresponding differences `Y` of `D_i`, a twice-orthogonalized
//! thin QR constructs `B = Y S⁺` on numerically independent columns. Each
//! correction adds `B(U_i^{k+1}-U_i^k)`. The verification rule is unchanged.
//! A memory of `r` adds `O(r n)` storage per slice of dimension `n`.
//!
//! Parallel work is across slices, with inner solver parallelism disabled.
//! Slices with more RHS calls on the previous sweep are submitted first,
//! while outputs and errors are committed in mesh order.
//! Acceleration depends on convergence in few sweeps and cheap, stable
//! coarse propagation. Increase `coarse_steps` when needed. This is not a
//! stiff solver.
//!
//! [midpoint extrapolation]: super::extrapolation

mod secant;

use super::OdeSolverMethod;
use super::Trajectory;
use super::extrapolation;
use super::extrapolation::ExtrapolationOptions;
use crate::cancellation;
use crate::kernels::dd::Dd;
use crate::kernels::ode_adaptive::OdeError;
use crate::kernels::ode_contract;
use crate::kernels::par;
use std::sync::atomic::AtomicBool;
use std::sync::atomic::AtomicUsize;
use std::sync::atomic::Ordering;

/// Verification criterion for the interface equations.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Convergence {
    /// Require bit identity with the sequential composition of fine slices.
    #[default]
    Exact,
    /// Compare the propagated defect at each interface with
    /// `atol + rtol * ||U_i||_∞`. All three parameters must be finite and
    /// nonnegative, with at least one positive tolerance.
    Transport {
        /// Upper bound on the infinity-norm Lipschitz constants of the fine maps.
        gain: f64,
        /// Absolute allowance at each interface.
        atol: f64,
        /// Relative allowance at each interface.
        rtol: f64,
    },
}

/// Matrix-free multisecant acceleration of the Parareal correction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SecantOptions {
    /// Number of recent interface samples per slice, at least one.
    /// No more than the state dimension are retained.
    pub memory: usize,
    /// Positive finite upper limit on the fitted Frobenius norm of the
    /// defect derivative. Directions exceeding this limit are discarded.
    pub max_gain: f64,
}

/// Propagators, convergence rule and hard resource limits.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PararealOptions {
    /// Per-slice fine solver controls. Its budgets apply to each fine solve.
    pub fine: ExtrapolationOptions,
    /// Number of uniform RK4 substeps per coarse propagation.
    pub coarse_steps: usize,
    /// Criterion on the numerical trajectory at the requested slice boundaries.
    pub convergence: Convergence,
    /// Optional low-rank model. The default uses the classical correction.
    pub acceleration: Option<SecantOptions>,
    /// Maximum number of parallel fine sweeps. The algorithm never needs
    /// more sweeps than the number of slices.
    pub max_iterations: usize,
    /// Aggregate hard RHS limit across prediction, all coarse corrections,
    /// fine solves, startup probes and rejected trials.
    pub max_evaluations: usize,
}

impl Default for PararealOptions {
    fn default() -> Self {
        Self {
            fine: ExtrapolationOptions::default(),
            coarse_steps: 1,
            convergence: Convergence::Exact,
            acceleration: None,
            max_iterations: usize::MAX,
            max_evaluations: usize::MAX,
        }
    }
}

/// A fine sweep, before any subsequent coarse correction.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sweep {
    /// Number of slices already locked on entry to the sweep.
    pub locked: usize,
    /// Number of fresh fine propagations in the remaining suffix.
    pub fine_solves: usize,
    /// Number of RHS calls by fresh fine propagations in this sweep.
    pub fine_evaluations: usize,
    /// Maximum fresh single-slice RHS count in this sweep.
    pub longest_fine_solve: usize,
    /// Number of consecutive slices from the start agreeing bitwise with
    /// the sequential fine solution at their output interfaces.
    pub exact_prefix: usize,
    /// Largest infinity norm of the interface defects in this trajectory.
    pub max_defect: f64,
    /// Maximum scaled propagated defect in transport mode. May be infinite
    /// if the estimate overflows or a positive defect has zero allowance.
    pub transport_ratio: Option<f64>,
}

/// States at the supplied boundaries, convergence history and work counters.
#[derive(Clone, Debug, PartialEq)]
pub struct PararealSolution {
    /// One state for every supplied time, in integration order.
    pub trajectory: Trajectory,
    /// One diagnostic record per parallel sweep.
    pub sweeps: Vec<Sweep>,
    /// Total number of RHS invocations, including all coarse evaluations.
    pub nfev: usize,
    /// Subset of `nfev` spent on prediction and coarse correction.
    pub coarse_evaluations: usize,
    /// Total rejected adaptive macro steps across all fine solves.
    pub fine_rejections: usize,
    /// Number of corrections using a nonempty multisecant model.
    pub accelerated_corrections: usize,
    /// Secant columns rejected as unresolved, dependent or over the gain limit.
    pub discarded_directions: usize,
}

/// Failure to obtain a verified trajectory.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PararealError {
    /// Invalid setup or host cancellation.
    Problem(OdeError),
    /// A fixed-step RK4 propagation failed on a zero-based slice index.
    Coarse(usize, OdeError),
    /// An adaptive propagation failed on a zero-based slice index.
    Fine(usize, OdeError),
    /// The corrected interface leaving this zero-based slice was nonfinite.
    Correction(usize),
    /// An attempted batch would exceed the aggregate RHS budget.
    EvaluationLimit,
    /// The last verified sweep still failed the requested convergence test.
    IterationLimit(Sweep),
}

impl std::fmt::Display for PararealError {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        match self {
            | Self::Problem(error) => error.fmt(f),
            | Self::Coarse(slice, error) => {
                write!(f, "coarse propagation failed on slice {slice}: {error}")
            },
            | Self::Fine(slice, error) => {
                write!(f, "fine propagation failed on slice {slice}: {error}")
            },
            | Self::Correction(slice) => {
                write!(f, "nonfinite Parareal correction on slice {slice}")
            },
            | Self::EvaluationLimit => f.write_str("Parareal RHS budget exhausted"),
            | Self::IterationLimit(last) => {
                write!(
                    f,
                    "Parareal iteration limit reached with exact prefix {} and maximum defect {}",
                    last.exact_prefix, last.max_defect
                )
            },
        }
    }
}

impl std::error::Error for PararealError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            | Self::Problem(error) | Self::Coarse(_, error) | Self::Fine(_, error) => Some(error),
            | _ => None,
        }
    }
}

fn checkpoint() -> Result<(), PararealError> {
    cancellation::checkpoint().map_err(|_| PararealError::Problem(OdeError::Cancelled))
}

struct Budget {
    remaining: AtomicUsize,
    exceeded: AtomicBool,
}

impl Budget {
    // One atomic reservation for a coarse propagation or adaptive attempt.
    // No contended operation occurs in an individual RK stage.
    fn reserve(
        &self,
        count: usize,
    ) -> Result<(), OdeError> {
        if self.exceeded.load(Ordering::Relaxed)
            || self
                .remaining
                .try_update(Ordering::Relaxed, Ordering::Relaxed, |left| {
                    left.checked_sub(count)
                })
                .is_err()
        {
            self.exceeded.store(true, Ordering::Relaxed);
            return Err(OdeError::StepLimit);
        }
        Ok(())
    }
}

impl PararealOptions {
    fn validate(
        &self,
        times: &[f64],
        initial: &[f64],
    ) -> Result<(), PararealError> {
        let invalid = PararealError::Problem(OdeError::Invalid);
        if times.len() < 2
            || self.coarse_steps == 0
            || self.coarse_steps.checked_mul(4).is_none()
            || self.max_evaluations == 0
            || self.max_iterations == 0
        {
            return Err(invalid);
        }
        if let Some(model) = self.acceleration
            && (model.memory == 0 || !model.max_gain.is_finite() || model.max_gain <= 0.0)
        {
            return Err(invalid);
        }
        self.fine
            .validate(times[0], times[1], initial)
            .map_err(PararealError::Problem)?;
        let forward = times[1] > times[0];
        for pair in times.windows(2) {
            ode_contract::checked_advance(pair[0], pair[1], forward).map_err(|_| invalid)?;
        }
        if let Convergence::Transport { gain, atol, rtol } = self.convergence
            && (!gain.is_finite()
                || gain < 0.0
                || !atol.is_finite()
                || atol < 0.0
                || !rtol.is_finite()
                || rtol < 0.0
                || (atol <= 0.0 && rtol <= 0.0))
        {
            return Err(invalid);
        }
        Ok(())
    }
}

struct Coarse {
    rates: [Vec<f64>; 4],
    stage: Vec<f64>,
    steps: usize,
    evaluations: usize,
}

impl Coarse {
    fn new(
        width: usize,
        steps: usize,
    ) -> Self {
        let (rates, stage) = super::fixed_scratch(width, OdeSolverMethod::RungeKutta4);
        Self {
            rates,
            stage,
            steps,
            evaluations: 0,
        }
    }

    fn propagate(
        &mut self,
        f: &impl Fn(f64, &[f64], &mut [f64]),
        times: &[f64],
        index: usize,
        initial: &[f64],
        budget: &Budget,
    ) -> Result<Vec<f64>, PararealError> {
        checkpoint()?;
        let calls = 4 * self.steps;
        budget
            .reserve(calls)
            .map_err(|_| PararealError::EvaluationLimit)?;
        let (start, end) = (times[index], times[index + 1]);
        let mut time = start;
        let mut state = initial.to_vec();
        let checked = ode_contract::checked_rhs_with_stop(f, cancellation::is_cancelled);
        for j in 1..=self.steps {
            let (next, h) = ode_contract::fixed_step(start, end, j, self.steps, time)
                .map_err(|err| PararealError::Coarse(index, err))?;
            let middle = time + 0.5 * h;
            if middle <= time.min(next) || middle >= time.max(next) {
                return Err(PararealError::Coarse(index, OdeError::StepLimit));
            }
            // Reconstruct the exact supplied endpoint even if t + (next - t)
            // lost low bits through cancellation across the origin.
            let stage_rhs = |t: f64, y: &[f64], dy: &mut [f64]| {
                let t = if crate::kernels::exact_eq(t, time + h) {
                    next
                } else {
                    t
                };
                checked(t, y, dy);
            };
            super::advance(
                OdeSolverMethod::RungeKutta4,
                &stage_rhs,
                time,
                &mut state,
                h,
                &mut self.rates,
                &mut self.stage,
            );
            checkpoint()?;
            if state.iter().any(|value| !value.is_finite()) {
                return Err(PararealError::Coarse(index, OdeError::NonFinite));
            }
            time = next;
        }
        self.evaluations += calls;
        Ok(state)
    }
}

fn same_bits(
    a: &[f64],
    b: &[f64],
) -> bool {
    a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
}

fn norm_inf(state: &[f64]) -> f64 {
    state
        .iter()
        .fold(0.0_f64, |norm, value| norm.max(value.abs()))
}

// Round nonzero contributions outwards. In particular, underflow of a
// positive propagated error cannot turn it into an exactly verified zero.
fn transport(
    gain: f64,
    prior: f64,
    defect: f64,
) -> f64 {
    let propagated = if gain > 0.0 && prior > 0.0 {
        (gain * prior).next_up()
    } else {
        0.0
    };
    if defect > 0.0 {
        (propagated + defect.next_up()).next_up()
    } else {
        propagated
    }
}

fn conservative_ratio(
    error: f64,
    atol: f64,
    rtol: f64,
    endpoint: &[f64],
) -> f64 {
    if error <= 0.0 {
        return 0.0;
    }
    let relative = (rtol * norm_inf(endpoint)).next_down().max(0.0);
    let scale = (atol + relative).next_down().max(0.0);
    ode_contract::scaled_ratio(error, scale).next_up()
}

struct Iterates {
    // All vectors indexed by slice. There is no coarse propagation on the
    // last slice: its fine endpoint closes the trajectory unconditionally.
    inputs: Vec<Vec<f64>>,
    coarse: Vec<Vec<f64>>,
    fine: Vec<Vec<f64>>,
    pending: Vec<usize>,
    last_work: Vec<usize>,
    models: Vec<secant::Model>,
    accelerated: usize,
    discarded: usize,
    locked: usize,
}

impl Iterates {
    fn predict(
        f: &impl Fn(f64, &[f64], &mut [f64]),
        initial: &[f64],
        times: &[f64],
        solver: &mut Coarse,
        budget: &Budget,
    ) -> Result<Self, PararealError> {
        let n = times.len() - 1;
        let mut inputs = Vec::with_capacity(n);
        let mut coarse = Vec::with_capacity(n - 1);
        inputs.push(initial.to_vec());
        for i in 0..n - 1 {
            let prediction = solver.propagate(f, times, i, &inputs[i], budget)?;
            inputs.push(prediction.clone());
            coarse.push(prediction);
        }
        Ok(Self {
            inputs,
            coarse,
            fine: vec![Vec::new(); n],
            pending: (0..n).collect(),
            last_work: vec![0; n],
            models: Vec::new(),
            accelerated: 0,
            discarded: 0,
            locked: 0,
        })
    }

    fn refresh(
        &mut self,
        f: &(impl Fn(f64, &[f64], &mut [f64]) + Sync),
        times: &[f64],
        options: &PararealOptions,
        budget: &Budget,
    ) -> Result<usize, PararealError> {
        if options.acceleration.is_some() && self.models.is_empty() {
            self.models
                .resize_with(self.coarse.len(), secant::Model::default);
        }
        let duration = |i: usize| (times[i + 1] - times[i]).abs();
        self.pending.sort_unstable_by(|&a, &b| {
            self.last_work[b]
                .cmp(&self.last_work[a])
                .then_with(|| duration(b).total_cmp(&duration(a)))
                .then_with(|| a.cmp(&b))
        });
        let mut results = par::map_indexed(self.pending.len(), 2, |job| {
            let i = self.pending[job];
            let solved = extrapolation::solve_slice(
                f,
                &self.inputs[i],
                (times[i], times[i + 1]),
                &options.fine,
                &|count| budget.reserve(count),
            )
            .map(|output| {
                let fit = options
                    .acceleration
                    .filter(|_| i > self.locked && i < self.coarse.len())
                    .map(|model| {
                        self.models[i].fit(&self.inputs[i], &output.state, &self.coarse[i], model)
                    });
                (output, fit)
            });
            (i, solved)
        });
        // The global limit is independent of which worker reached it first.
        // Otherwise report the failure at the lowest failing slice.
        checkpoint()?;
        if budget.exceeded.load(Ordering::Relaxed) {
            return Err(PararealError::EvaluationLimit);
        }
        let mut rejections = 0;
        results.sort_unstable_by_key(|(index, _)| *index);
        for (i, result) in results {
            let (endpoint, fit) = result.map_err(|error| PararealError::Fine(i, error))?;
            rejections += endpoint.rejected;
            self.last_work[i] = endpoint.nfev;
            if let (Some(model), Some(fit)) = (options.acceleration, fit) {
                self.discarded += self.models[i].commit(fit, model.memory);
            }
            self.fine[i] = endpoint.state;
        }
        Ok(rejections)
    }

    fn assess(
        &self,
        convergence: Convergence,
    ) -> Sweep {
        let mut exact_prefix = self.locked;
        let mut max_defect = 0.0_f64;
        let mut bound = 0.0;
        let mut worst = 0.0_f64;
        for i in self.locked..self.inputs.len() {
            let fine = &self.fine[i];
            let endpoint = self.inputs.get(i + 1).unwrap_or(fine);
            let identical = same_bits(fine, endpoint);
            if i == exact_prefix && identical {
                exact_prefix += 1;
            }
            let defect = fine
                .iter()
                .zip(endpoint)
                .fold(0.0_f64, |norm, (a, b)| norm.max((a - b).abs()));
            max_defect = max_defect.max(defect);
            if let Convergence::Transport { gain, atol, rtol } = convergence {
                bound = transport(gain, bound, defect);
                // Bitwise cache validity includes signed zero, even when
                // the norm cannot distinguish the two callback inputs.
                if !identical && defect <= 0.0 {
                    worst = f64::INFINITY;
                }
                worst = worst.max(conservative_ratio(bound, atol, rtol, endpoint));
            }
        }
        Sweep {
            locked: self.locked,
            fine_solves: self.pending.len(),
            fine_evaluations: self.pending.iter().map(|&i| self.last_work[i]).sum(),
            longest_fine_solve: self
                .pending
                .iter()
                .map(|&i| self.last_work[i])
                .max()
                .unwrap_or(0),
            exact_prefix,
            max_defect,
            transport_ratio: match convergence {
                | Convergence::Exact => None,
                | Convergence::Transport { .. } => Some(worst),
            },
        }
    }

    fn correct(
        &mut self,
        f: &impl Fn(f64, &[f64], &mut [f64]),
        times: &[f64],
        first: usize,
        solver: &mut Coarse,
        budget: &Budget,
    ) -> Result<(), PararealError> {
        // The first unresolved slice has the exact starting state. Its new
        // output is F_i(U_i), and it never needs to be evaluated again.
        self.pending.clear();
        let mut changed = false;
        let mut corrected = Vec::new();
        for i in first..self.coarse.len() {
            checkpoint()?;
            if changed {
                self.pending.push(i);
                let next_coarse = solver.propagate(f, times, i, &self.inputs[i], budget)?;
                let prediction = self
                    .models
                    .get(i)
                    .and_then(|model| model.predict(&self.inputs[i]));
                self.accelerated += usize::from(prediction.is_some());
                corrected.clear();
                for (j, ((&fine, &new), &old)) in self.fine[i]
                    .iter()
                    .zip(&next_coarse)
                    .zip(&self.coarse[i])
                    .enumerate()
                {
                    let shift = prediction.as_ref().map_or(0.0, |change| change[j]);
                    let value = if crate::kernels::exact_eq(new, old)
                        && crate::kernels::exact_eq(shift, 0.0)
                    {
                        fine
                    } else {
                        let delta = Dd::from_f64(new) - Dd::from_f64(old);
                        (Dd::from_f64(fine) + delta + Dd::from_f64(shift)).hi
                    };
                    if !value.is_finite() {
                        return Err(PararealError::Correction(i));
                    }
                    corrected.push(value);
                }
                self.coarse[i] = next_coarse;
            } else {
                corrected.clone_from(&self.fine[i]);
            }
            changed = !same_bits(&corrected, &self.inputs[i + 1]);
            if changed {
                std::mem::swap(&mut self.inputs[i + 1], &mut corrected);
            }
        }
        if changed {
            self.pending.push(self.inputs.len() - 1);
        }
        // Retire full state vectors when the prefix advances. The solution
        // still needs its interfaces, but their models and caches are dead.
        for i in self.locked..=first {
            self.fine[i] = Vec::new();
            self.coarse[i] = Vec::new();
            if let Some(model) = self.models.get_mut(i) {
                *model = secant::Model::default();
            }
        }
        // Every pending slice will be recomputed before the next assessment.
        // Release its stale endpoint and basis before allocating worker data.
        for &i in &self.pending {
            self.fine[i] = Vec::new();
            if let Some(model) = self.models.get_mut(i) {
                model.retire_basis();
            }
        }
        self.locked = first + 1;
        Ok(())
    }
}

/// Solve on a strictly monotone, possibly nonuniform grid of slice boundaries.
///
/// `f(t, y, dy)` must be deterministic and thread-safe and must write all
/// entries of `dy`. Time slices can run in either direction. A mesh with
/// two boundaries uses one fine solve and no coarse steps.
///
/// # Errors
/// Returns [`PararealError`] for invalid inputs, failed propagators,
/// cancellation, budget exhaustion or failure to meet the requested
/// verification criterion. No unverified trajectory is returned.
pub fn solve(
    f: impl Fn(f64, &[f64], &mut [f64]) + Sync,
    initial: &[f64],
    times: &[f64],
    options: &PararealOptions,
) -> Result<PararealSolution, PararealError> {
    options.validate(times, initial)?;
    checkpoint()?;
    let budget = Budget {
        remaining: AtomicUsize::new(options.max_evaluations),
        exceeded: AtomicBool::new(false),
    };
    let mut coarse = Coarse::new(initial.len(), options.coarse_steps);
    let mut iterates = Iterates::predict(&f, initial, times, &mut coarse, &budget)?;
    let mut sweeps = Vec::new();
    let mut fine_rejections = 0;
    loop {
        checkpoint()?;
        fine_rejections += iterates.refresh(&f, times, options, &budget)?;
        let report = iterates.assess(options.convergence);
        sweeps.push(report);
        checkpoint()?;
        if report.exact_prefix == iterates.inputs.len()
            || report.transport_ratio.is_some_and(|ratio| ratio <= 1.0)
        {
            let mut y = iterates.inputs;
            y.push(
                iterates
                    .fine
                    .pop()
                    .ok_or(PararealError::Problem(OdeError::Invalid))?,
            );
            return Ok(PararealSolution {
                trajectory: Trajectory { t: times.to_vec(), y },
                sweeps,
                nfev: options.max_evaluations - budget.remaining.load(Ordering::Relaxed),
                coarse_evaluations: coarse.evaluations,
                fine_rejections,
                accelerated_corrections: iterates.accelerated,
                discarded_directions: iterates.discarded,
            });
        }
        if sweeps.len() >= options.max_iterations {
            return Err(PararealError::IterationLimit(report));
        }
        iterates.correct(&f, times, report.exact_prefix, &mut coarse, &budget)?;
    }
}

#[cfg(test)]
mod tests;
