//! Parallel modified-midpoint extrapolation for smooth, nonstiff systems.
//!
//! For a macro step of length `h`, each even grid size `m` gives a smoothed
//! endpoint `M_m` with an asymptotic expansion in even powers of `1/m`.
//! The degree `k-1` interpolant through `(1/m², M_m)` evaluated at zero gives
//! `T_k`, of classical order `2k`. In particular,
//!
//! ```text
//! T_k = Σ_i w_i M_{m_i},   w_i = ∏_{j≠i} m_i² / (m_i² - m_j²).
//! ```
//!
//! Every prefix of the mesh sequence has `Σ |w_i| ≤ 16`, limiting the
//! amplification of independent absolute perturbations in the endpoints.
//! [Double-double](crate::kernels::dd) arithmetic retains sub-ulp increments
//! through the recurrences, extrapolation and subsequent accepted steps.
//! The right-hand side and reported states use ordinary `f64`.
//!
//! The estimate `T_k - T_{k-1}` has leading order `h^(2k-1)`. The controller
//! compares predicted progress per cost at adjacent orders. After sharing the
//! initial slope, independent grids need `Σ m_i` evaluations and have a
//! critical path of `max m_i` evaluations. Their geometric mean (including
//! the shared evaluation in each cost) trades off total work and latency
//! without making the numerical method depend on the worker count.
//!
//! [`solve`] saves a full trajectory. [`solve_final`] keeps only the current
//! state and aggregate diagnostics as the integration advances.
//!
//! Local estimates are **not bounds**. Resolve forcing frequencies with
//! `hmax` and split at known discontinuities. For stiff systems use
//! [Radau or BDF](crate::kernels::ode_stiff).

use super::Trajectory;
use crate::cancellation::checkpoint;
use crate::kernels::dd::Dd;
use crate::kernels::ode_adaptive::OdeError;
use crate::kernels::ode_adaptive::OdeOptions;
use crate::kernels::ode_contract;
use crate::kernels::par;

// Greedily take the first larger even m satisfying the prefix condition.
// The harmonic sequence 2, 4, ..., 20 would amplify perturbations by > 552.
const GRIDS: [usize; 10] = [2, 4, 6, 8, 10, 14, 18, 26, 34, 46];

/// Step limits, evaluation budget and permitted classical orders.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ExtrapolationOptions {
    /// Error tolerances, step bounds and attempt limit, including rejections.
    pub ode: OdeOptions,
    /// Smallest even order allowed, from 4 through 20.
    pub min_order: usize,
    /// Largest even order allowed, from `min_order` through 20.
    pub max_order: usize,
    /// Hard limit on RHS calls, including the startup probe and rejected steps.
    /// Each parallel batch is budgeted in full before any worker starts.
    pub max_evaluations: usize,
}

impl Default for ExtrapolationOptions {
    fn default() -> Self {
        Self {
            ode: OdeOptions::default(),
            min_order: 4,
            max_order: 20,
            max_evaluations: usize::MAX,
        }
    }
}

/// Accepted endpoints and diagnostics. Entry `i` of each per-step array
/// corresponds to the interval from `trajectory.t[i]` to `trajectory.t[i+1]`.
#[derive(Clone, Debug, PartialEq)]
pub struct ExtrapolationSolution {
    /// Initial sample followed by the accepted endpoints.
    pub trajectory: Trajectory,
    /// Classical order of each accepted step.
    pub orders: Vec<usize>,
    /// Weighted RMS local error estimate on each accepted step, at most one.
    pub error_ratios: Vec<f64>,
    /// Actual RHS evaluations, including the startup probe and rejected steps.
    pub nfev: usize,
    /// Number of rejected macro steps.
    pub rejected: usize,
}

/// Endpoint and aggregate diagnostics from [`solve_final`].
#[derive(Clone, Debug, PartialEq)]
pub struct FinalState {
    /// State at the requested final time.
    pub state: Vec<f64>,
    /// Number of accepted macro steps.
    pub accepted: usize,
    /// Number of rejected macro steps.
    pub rejected: usize,
    /// Actual RHS evaluations, including the startup probe and rejected steps.
    pub nfev: usize,
    /// Largest weighted RMS local error estimate over accepted steps.
    pub max_error_ratio: f64,
}

#[derive(Clone, Copy)]
struct Window<'a> {
    start: f64,
    end: f64,
    state: &'a [Dd],
    slope: &'a [f64],
}

fn finite(values: &[f64]) -> Result<(), OdeError> {
    checkpoint()?;
    if values.iter().all(|value| value.is_finite()) {
        Ok(())
    } else {
        Err(OdeError::NonFinite)
    }
}

impl Window<'_> {
    // z_0 = y, z_1 = y + d f_0, z_{i+1} = z_{i-1} + 2 d f_i.
    // The final averaging damps the alternating parasitic mode.
    fn midpoint(
        self,
        f: &impl Fn(f64, &[f64], &mut [f64]),
        m: usize,
    ) -> Result<Vec<Dd>, OdeError> {
        checkpoint()?;
        let delta = Dd::from_f64(self.end - self.start) / Dd::from_f64(m as f64);
        if crate::kernels::exact_eq(delta.hi, 0.0) {
            return Err(OdeError::StepLimit);
        }
        let mut previous = self.state.to_vec();
        let mut current: Vec<_> = self
            .state
            .iter()
            .zip(self.slope)
            .map(|(&y, &slope)| y + delta * Dd::from_f64(slope))
            .collect();
        let mut scratch = crate::kernels::reuse::f64_scratch(2 * current.len());
        scratch.resize(2 * current.len(), 0.0);
        let (input, rate) = scratch.split_at_mut(current.len());
        let mut time = self.start;
        for i in 1..=m {
            (time, _) = ode_contract::fixed_step(self.start, self.end, i, m, time)?;
            for (dst, src) in input.iter_mut().zip(&current) {
                *dst = src.hi;
            }
            f(time, input, rate);
            finite(rate)?;
            if i == m {
                let half = Dd::from_f64(0.5);
                for ((value, old), &slope) in current.iter_mut().zip(previous).zip(rate.iter()) {
                    let increment = delta * Dd::from_f64(slope);
                    // Sum before halving to preserve stationary subnormals.
                    // Near overflow, first give each term exponent headroom.
                    let largest = value.hi.abs().max(old.hi.abs()).max(increment.hi.abs());
                    *value = if largest <= f64::MAX / 4.0 {
                        half * (*value + old + increment)
                    } else {
                        half * *value + half * old + half * increment
                    };
                }
                break;
            }
            for (old, &slope) in previous.iter_mut().zip(rate.iter()) {
                let increment = delta * Dd::from_f64(slope);
                *old += increment;
                *old += increment;
            }
            std::mem::swap(&mut previous, &mut current);
        }
        if current.iter().all(|value| value.is_finite()) {
            Ok(current)
        } else {
            Err(OdeError::NonFinite)
        }
    }

    fn endpoints(
        self,
        f: &(impl Fn(f64, &[f64], &mut [f64]) + Sync),
        k: usize,
    ) -> Result<Vec<Vec<Dd>>, OdeError> {
        let work = self
            .state
            .len()
            .saturating_mul(16)
            .saturating_mul(grid_work(k) / k);
        let grain = if crate::execution::should_split_work(k, work) {
            2
        } else {
            usize::MAX
        };
        // Submit long grids first. Restore mesh order before any reduction.
        let mut rows =
            par::try_map_indexed(k, grain, |index| self.midpoint(f, GRIDS[k - 1 - index]))?;
        rows.reverse();
        Ok(rows)
    }
}

fn grid_work(k: usize) -> usize {
    GRIDS.iter().take(k).sum()
}

fn weight(
    mesh: &[usize],
    m: usize,
) -> f64 {
    let square = (m as f64).powi(2);
    mesh.iter()
        .filter(|&&other| other != m)
        .map(|&other| square / (square - (other as f64).powi(2)))
        .product()
}

// Anchor at the finest mesh. Only differences are multiplied by possibly
// large weights, and an exactly constant table is reproduced exactly.
fn extrapolate(rows: &[Vec<Dd>]) -> Result<Vec<Dd>, OdeError> {
    let (anchor, rest) = rows.split_last().ok_or(OdeError::Invalid)?;
    let mut result = anchor.clone();
    for (&m, row) in GRIDS.iter().zip(rest) {
        let coefficient = Dd::from_f64(weight(&GRIDS[..rows.len()], m));
        for ((value, &fine), &coarse) in result.iter_mut().zip(anchor).zip(row) {
            *value += coefficient * (coarse - fine);
        }
    }
    if result.iter().all(|value| value.is_finite()) {
        Ok(result)
    } else {
        Err(OdeError::NonFinite)
    }
}

fn error_ratio(
    start: &[Dd],
    high: &[Dd],
    low: &[Dd],
    options: &OdeOptions,
) -> f64 {
    ode_contract::rms(
        start.iter().zip(high).zip(low).map(|((&a, &b), &c)| {
            let scale = options.atol + options.rtol * a.hi.abs().max(b.hi.abs());
            ode_contract::scaled_ratio((b - c).hi, scale)
        }),
        start.len(),
    )
}

fn growth(
    k: usize,
    error: f64,
) -> f64 {
    (0.9 * error.powf(-1.0 / (2.0 * k as f64 - 1.0))).clamp(0.1, 4.0)
}

fn efficiency(
    k: usize,
    factor: f64,
) -> f64 {
    let work = 1 + grid_work(k);
    let span = 1 + GRIDS[k - 1];
    factor / ((work * span) as f64).sqrt()
}

impl ExtrapolationOptions {
    pub(super) fn validate(
        &self,
        t0: f64,
        t1: f64,
        y0: &[f64],
    ) -> Result<(), OdeError> {
        ode_contract::validate_problem(t0, t1, y0, &self.ode, &[])?;
        if self.min_order < 4
            || self.max_order > 2 * GRIDS.len()
            || self.max_order < self.min_order
            || !self.min_order.is_multiple_of(2)
            || !self.max_order.is_multiple_of(2)
            || self.max_evaluations == 0
        {
            return Err(OdeError::Invalid);
        }
        Ok(())
    }

    // The work model affects the NEXT proposal only. The current endpoint
    // must pass the measured embedded test, even when promotion looks cheap.
    fn propose(
        &self,
        k: usize,
        error: f64,
        prior_error: Option<f64>,
        step: f64,
    ) -> (usize, f64) {
        let cap = self.ode.hmax / step;
        let base = growth(k, error).min(cap);
        let score = efficiency(k, base);
        if let Some(prior) = prior_error {
            if error <= 1.0 && 2 * k > self.min_order {
                let lower = growth(k - 1, prior).min(base);
                if efficiency(k - 1, lower) > 1.1 * score {
                    return (k - 1, lower);
                }
            }
            // E_k ~ |c_{k-1}| h^(2k-1) / prod_{i<k} m_i². Extrapolate
            // consecutive coefficient ratios, allowing at most twofold
            // growth in one transition and requiring a 10% efficiency gain.
            if 2 * k < self.max_order && prior.is_finite() && prior > error && error > 0.0 {
                let mesh_ratio = GRIDS[k - 2] as f64 / GRIDS[k - 1] as f64;
                let forecast = error * (error / prior) * mesh_ratio.powi(2);
                let higher = growth(k + 1, forecast).min(2.0 * base).min(cap);
                if efficiency(k + 1, higher) > 1.1 * score {
                    return (k + 1, higher);
                }
            }
        } else if 2 * k < self.max_order && error > 0.05 && base < cap {
            // Order four has no still lower embedded pair.
            return (k + 1, base);
        }
        (k, base)
    }
}

fn next_time(
    time: f64,
    bound: f64,
    magnitude: f64,
    options: &OdeOptions,
) -> Result<f64, OdeError> {
    let forward = bound > time;
    let remaining = (bound - time).abs();
    let mut limit = magnitude.min(options.hmax);
    // Repeated capped additions (e.g. hmax = 0.1) can otherwise leave a
    // remainder of only a few ulps, too short to fit the midpoint grids.
    if remaining > limit && remaining - limit < 0.125 * limit {
        limit = (0.5 * remaining).max(options.hmin);
    }
    let mut next = if remaining <= limit {
        bound
    } else if forward {
        time + limit
    } else {
        time - limit
    };
    if (next - time).abs() > options.hmax {
        next = if forward {
            next.next_down()
        } else {
            next.next_up()
        };
    }
    if (next - time).abs() < options.hmin && remaining > options.hmin {
        next = if forward {
            next.next_up()
        } else {
            next.next_down()
        };
    }
    let actual = ode_contract::checked_advance(time, next, forward)?.abs();
    if actual > options.hmax || (actual < options.hmin && remaining > options.hmin) {
        return Err(OdeError::StepLimit);
    }
    Ok(next)
}

/// Integrate `y' = f(t, y)` forward or backward with order and step control.
///
/// The callback must be thread-safe, deterministic and write every component.
/// Use [a scoped pool](crate::execution::with_scoped_pool) to restrict workers.
/// Equal minimum and maximum orders fix the order while retaining step control.
///
/// # Errors
/// Returns [`OdeError::Invalid`] for malformed inputs, [`OdeError::StepLimit`]
/// when a budget or representability limit is hit, [`OdeError::NonFinite`]
/// on invalid rates or states, or [`OdeError::Cancelled`] on host cancellation.
pub fn solve(
    f: impl Fn(f64, &[f64], &mut [f64]) + Sync,
    y0: &[f64],
    t_span: (f64, f64),
    options: &ExtrapolationOptions,
) -> Result<ExtrapolationSolution, OdeError> {
    let mut trajectory = Trajectory {
        t: vec![t_span.0],
        y: vec![y0.to_vec()],
    };
    let mut orders = Vec::new();
    let mut error_ratios = Vec::new();
    let result = integrate(f, y0, t_span, options, None, |time, state, order, error| {
        trajectory.t.push(time);
        trajectory.y.push(state.to_vec());
        orders.push(order);
        error_ratios.push(error);
    })?;
    Ok(ExtrapolationSolution {
        trajectory,
        orders,
        error_ratios,
        nfev: result.nfev,
        rejected: result.rejected,
    })
}

/// Run the same steps as [`solve`] without retaining the trajectory. With
/// state dimension `n` and maximum order `2k`, storage is `O(n k)` independent
/// of the number of accepted steps.
///
/// # Errors
/// The same validation, budget and cancellation errors as [`solve`].
pub fn solve_final(
    f: impl Fn(f64, &[f64], &mut [f64]) + Sync,
    y0: &[f64],
    t_span: (f64, f64),
    options: &ExtrapolationOptions,
) -> Result<FinalState, OdeError> {
    integrate(f, y0, t_span, options, None, |_, _, _, _| {})
}

// A time-parallel outer driver owns the workers and a shared RHS budget.
pub(super) fn solve_slice(
    f: &(impl Fn(f64, &[f64], &mut [f64]) + Sync),
    y0: &[f64],
    t_span: (f64, f64),
    options: &ExtrapolationOptions,
    reserve: &(impl Fn(usize) -> Result<(), OdeError> + Sync),
) -> Result<FinalState, OdeError> {
    crate::execution::with_scoped_pool(Some(1), || {
        integrate(f, y0, t_span, options, Some(reserve), |_, _, _, _| {})
    })
}

fn integrate(
    f: impl Fn(f64, &[f64], &mut [f64]) + Sync,
    y0: &[f64],
    (t0, t1): (f64, f64),
    options: &ExtrapolationOptions,
    reserve: Option<&dyn Fn(usize) -> Result<(), OdeError>>,
    mut record: impl FnMut(f64, &[f64], usize, f64),
) -> Result<FinalState, OdeError> {
    options.validate(t0, t1, y0)?;
    let ode = &options.ode;
    checkpoint()?;
    let f = ode_contract::checked_rhs(f);
    let mut k = 8_usize.clamp(options.min_order, options.max_order) / 2;
    let mut state: Vec<_> = y0.iter().copied().map(Dd::from_f64).collect();
    let mut slope = vec![0.0; y0.len()];
    let mut time = t0;
    let mut step = ode.h0.map(f64::abs);
    let mut retry = false;
    let mut out = FinalState {
        state: y0.to_vec(),
        accepted: 0,
        nfev: 0,
        rejected: 0,
        max_error_ratio: 0.0,
    };
    for _ in 0..ode.max_steps {
        checkpoint()?;
        // Reserve all calls atomically with respect to the attempt, without
        // a shared counter or a race between workers near the budget limit.
        let calls = grid_work(k) + usize::from(!retry) + usize::from(step.is_none());
        if calls > options.max_evaluations - out.nfev {
            return Err(OdeError::StepLimit);
        }
        if let Some(reserve) = reserve {
            reserve(calls)?;
        }
        if !retry {
            f(time, &out.state, &mut slope);
            finite(&slope)?;
            out.nfev += 1;
        }
        let magnitude = if let Some(h) = step {
            h
        } else {
            let probe_invalid = std::cell::Cell::new(false);
            let estimate = ode_contract::initial_step(
                &|t, y, dy| {
                    f(t, y, dy);
                    probe_invalid.set(dy.iter().any(|value| !value.is_finite()));
                },
                time,
                y0,
                &slope,
                ode_contract::InitialStepOptions {
                    rtol: ode.rtol,
                    atol: ode.atol,
                    bound: t1,
                    max_step: ode.hmax,
                    order: (2 * k) as f64,
                },
            );
            checkpoint()?;
            if probe_invalid.get() {
                return Err(OdeError::NonFinite);
            }
            out.nfev += estimate.evaluations;
            let toward_bound = if t1 > t0 {
                t0.next_up()
            } else {
                t0.next_down()
            };
            // The common startup estimate only needs a representable endpoint.
            // Here even the smallest substep must advance the clock.
            let resolution = (toward_bound - t0).abs() * GRIDS[k - 1] as f64;
            estimate.step.max(resolution)
        };
        let end = next_time(time, t1, magnitude.max(ode.hmin), ode)?;
        let h = (end - time).abs();
        let rows = Window {
            start: time,
            end,
            state: &state,
            slope: &slope,
        }
        .endpoints(&f, k)?;
        let high = extrapolate(&rows)?;
        let low = extrapolate(&rows[..k - 1])?;
        let error = error_ratio(&state, &high, &low, ode);
        let prior = if k > 2 {
            Some(error_ratio(
                &state,
                &low,
                &extrapolate(&rows[..k - 2])?,
                ode,
            ))
        } else {
            None
        };
        if error.is_nan() || prior.is_some_and(f64::is_nan) {
            return Err(OdeError::NonFinite);
        }
        out.nfev += grid_work(k);
        let (next_k, factor) = options.propose(k, error, prior, h);
        checkpoint()?;
        if error <= 1.0 {
            time = end;
            state = high;
            for (dst, src) in out.state.iter_mut().zip(&state) {
                *dst = src.hi;
            }
            out.accepted += 1;
            out.max_error_ratio = out.max_error_ratio.max(error);
            record(time, &out.state, 2 * k, error);
            if crate::kernels::exact_eq(time, t1) {
                return Ok(out);
            }
            step = Some(
                h * if retry {
                    factor.min(1.0)
                } else {
                    factor
                },
            );
            retry = false;
        } else {
            out.rejected += 1;
            let reduced = (h * factor.min(growth(k, error))).max(ode.hmin);
            if reduced >= h {
                return Err(OdeError::StepLimit);
            }
            step = Some(reduced);
            retry = true;
        }
        k = next_k;
    }
    Err(OdeError::StepLimit)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;
    use std::sync::atomic::AtomicUsize;
    use std::sync::atomic::Ordering;

    #[test]
    fn meshes_limit_amplification_and_annihilate_even_powers() {
        for k in 1..=GRIDS.len() {
            let mesh = &GRIDS[..k];
            let amplification = mesh.iter().map(|&m| weight(mesh, m).abs()).sum::<f64>();
            assert!(amplification <= 16.0);
            for j in 0..k {
                let moment = mesh
                    .iter()
                    .map(|&m| weight(mesh, m) * (2.0 / m as f64).powi(2 * j as i32))
                    .sum::<f64>();
                let target = if j == 0 { 1.0 } else { 0.0 };
                assert!((moment - target).abs() < 1e-14);
            }
        }
    }

    #[test]
    fn prescribed_orders_recover_convergence_rates() -> Result<(), OdeError> {
        for order in [4, 6, 8, 10] {
            let run = |h| {
                let options = ExtrapolationOptions {
                    ode: OdeOptions {
                        h0: Some(h),
                        hmax: h,
                        rtol: 1.0,
                        ..OdeOptions::default()
                    },
                    min_order: order,
                    max_order: order,
                    ..ExtrapolationOptions::default()
                };
                solve(|_, y, dy| dy[0] = y[0], &[1.0], (0.0, 1.0), &options)
            };
            let coarse = run(0.5)?;
            let fine = run(0.25)?;
            assert_eq!(fine.orders, vec![order; 4]);
            let error = |out: &ExtrapolationSolution| {
                (out.trajectory.last()[0] - std::f64::consts::E).abs()
            };
            let observed = (error(&coarse) / error(&fine)).log2();
            assert!((observed - order as f64).abs() < 0.5);
        }
        Ok(())
    }

    #[test]
    fn variable_order_retries_and_counts_every_evaluation() -> Result<(), OdeError> {
        let calls = AtomicUsize::new(0);
        let options = ExtrapolationOptions {
            ode: OdeOptions {
                h0: Some(1.0),
                rtol: 1e-11,
                atol: 1e-13,
                ..OdeOptions::default()
            },
            ..ExtrapolationOptions::default()
        };
        let out = solve(
            |t, y, dy| {
                calls.fetch_add(1, Ordering::Relaxed);
                dy[0] = -y[0] + t * t + 2.0 * t;
            },
            &[1.0],
            (0.0, 10.0),
            &options,
        )?;
        assert!(out.rejected > 0);
        assert!(out.orders.windows(2).any(|p| p[0] < p[1]));
        assert_eq!(out.nfev, calls.load(Ordering::Relaxed));
        assert_eq!(out.orders.len() + 1, out.trajectory.t.len());
        assert_eq!(out.error_ratios.len(), out.orders.len());
        assert!(out.error_ratios.iter().all(|e| (0.0..=1.0).contains(e)));
        for (&time, state) in out.trajectory.t.iter().zip(&out.trajectory.y) {
            assert!((state[0] - time * time - (-time).exp()).abs() < 1e-10);
        }
        Ok(())
    }

    #[test]
    fn reverse_time_and_decimal_cap_respect_interval() -> Result<(), OdeError> {
        let options = ExtrapolationOptions {
            ode: OdeOptions {
                h0: Some(0.1),
                hmax: 0.1,
                ..OdeOptions::default()
            },
            ..ExtrapolationOptions::default()
        };
        for (start, end) in [(0.0_f64, 1.0_f64), (1.0, 0.0)] {
            let out = solve(
                |t, _, dy| {
                    assert!((0.0..=1.0).contains(&t));
                    dy[0] = t.cos();
                },
                &[start.sin()],
                (start, end),
                &options,
            )?;
            assert_eq!(out.trajectory.t.last(), Some(&end));
            assert!(out.trajectory.t.windows(2).all(|p| {
                let delta = p[1] - p[0];
                delta * (end - start) > 0.0 && delta.abs() <= options.ode.hmax
            }));
            assert!((out.trajectory.last()[0] - end.sin()).abs() < 1e-8);
        }
        Ok(())
    }

    #[test]
    fn stationary_subnormals_survive_endpoint_smoothing() -> Result<(), OdeError> {
        let smallest = f64::from_bits(1);
        let options = ExtrapolationOptions::default();
        let initial = [smallest, -smallest];
        let end = solve_final(|_, _, dy| dy.fill(0.0), &initial, (0.0, 1.0), &options)?;
        assert_eq!(end.state, initial);
        Ok(())
    }

    #[test]
    fn accumulated_sub_ulp_drift_survives_rounding() -> Result<(), OdeError> {
        let options = ExtrapolationOptions {
            ode: OdeOptions {
                h0: Some(0.125),
                hmax: 0.125,
                ..OdeOptions::default()
            },
            ..ExtrapolationOptions::default()
        };
        let out = solve(|_, _, dy| dy[0] = 1.0, &[1e16], (0.0, 4.0), &options)?;
        assert_eq!(out.trajectory.last(), &[1e16 + 4.0]);
        Ok(())
    }

    #[test]
    fn validation_and_budgets_precede_worker_launch() -> Result<(), OdeError> {
        let calls = AtomicUsize::new(0);
        let rhs = |_: f64, _: &[f64], dy: &mut [f64]| {
            calls.fetch_add(1, Ordering::Relaxed);
            dy[0] = 1.0;
        };
        let mut options = ExtrapolationOptions {
            ode: OdeOptions {
                h0: Some(1.0),
                ..OdeOptions::default()
            },
            min_order: 5,
            max_order: 8,
            max_evaluations: 20,
        };
        let run = |options: &ExtrapolationOptions| solve(rhs, &[1.0], (0.0, 1.0), options);
        assert_eq!(run(&options), Err(OdeError::Invalid));
        options.min_order = 4;
        assert_eq!(run(&options), Err(OdeError::StepLimit));
        assert_eq!(calls.load(Ordering::Relaxed), 0);
        options.max_evaluations += 1;
        assert_eq!(run(&options)?.nfev, 21);
        assert_eq!(calls.load(Ordering::Relaxed), 21);
        options.ode.max_steps = 1;
        assert_eq!(
            solve(|_, y, dy| dy[0] = y[0], &[1.0], (0.0, 1.0), &options),
            Err(OdeError::StepLimit)
        );
        Ok(())
    }

    #[test]
    fn invalid_rate_cancel_and_unrepresentable_substep_stop() {
        let options = ExtrapolationOptions::default();
        for stop_at in [0.0, 1e-20] {
            let out = solve(
                |t, _, dy| {
                    dy[0] = 1.0;
                    if t < stop_at {
                        dy[1] = 1.0;
                    }
                },
                &[1.0, 1.0],
                (0.0, 1.0),
                &options,
            );
            assert_eq!(out, Err(OdeError::NonFinite));
        }
        let tiny = (1.0, 1.0_f64.next_up());
        assert_eq!(
            solve(|_, _, dy| dy.fill(1.0), &[1.0], tiny, &options),
            Err(OdeError::StepLimit)
        );
        let token = Arc::new(AtomicBool::new(false));
        let _scope = crate::cancellation::install(Arc::clone(&token));
        let out = solve(
            |t, _, dy| {
                if t > 0.0 {
                    token.store(true, Ordering::Relaxed);
                }
                dy.fill(0.0);
            },
            &[1.0; 256],
            (0.0, 1.0),
            &ExtrapolationOptions {
                ode: OdeOptions {
                    h0: Some(1.0),
                    ..OdeOptions::default()
                },
                ..options
            },
        );
        assert_eq!(out, Err(OdeError::Cancelled));
    }

    #[test]
    fn final_only_matches_full_history_after_rejection() -> Result<(), OdeError> {
        let options = ExtrapolationOptions {
            ode: OdeOptions {
                h0: Some(2.0),
                ..OdeOptions::default()
            },
            ..ExtrapolationOptions::default()
        };
        let rhs = |_: f64, y: &[f64], dy: &mut [f64]| {
            dy[0] = y[1];
            dy[1] = -y[0];
        };
        let span = (7.0, -3.0);
        let initial = [1.0, 0.0];
        let full = solve(rhs, &initial, span, &options)?;
        let end = solve_final(rhs, &initial, span, &options)?;
        assert!(end.rejected > 0);
        assert_eq!(end.state, full.trajectory.last());
        assert_eq!(end.accepted, full.orders.len());
        assert_eq!(end.rejected, full.rejected);
        assert_eq!(end.nfev, full.nfev);
        let max_ratio = full.error_ratios.into_iter().fold(0.0, f64::max);
        assert_eq!(end.max_error_ratio.to_bits(), max_ratio.to_bits());
        assert!((end.state[0] - 10.0_f64.cos()).abs() < 1e-8);
        assert!((end.state[1] - 10.0_f64.sin()).abs() < 1e-8);
        Ok(())
    }

    #[test]
    fn one_and_many_workers_agree_at_order_twenty() -> Result<(), OdeError> {
        let run = |threads| {
            crate::execution::with_scoped_pool(Some(threads), || {
                let calls = AtomicUsize::new(0);
                let options = ExtrapolationOptions {
                    min_order: 20,
                    max_order: 20,
                    ..ExtrapolationOptions::default()
                };
                let out = solve(
                    |_, y, dy| {
                        calls.fetch_add(1, Ordering::Relaxed);
                        for (value, &component) in dy.iter_mut().zip(y) {
                            *value = -component;
                        }
                    },
                    &[1.0; 256],
                    (0.0, 1.0),
                    &options,
                )?;
                assert_eq!(out.nfev, calls.load(Ordering::Relaxed));
                assert_eq!(out.nfev, 1 + out.orders.len() * (1 + grid_work(10)));
                assert!((out.trajectory.last()[0] - (-1.0_f64).exp()).abs() < 1e-13);
                Ok::<_, OdeError>(out)
            })
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }
}
