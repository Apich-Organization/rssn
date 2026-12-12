//! Error-controlled stepping for the requested geometric method, without method substitution.
use super::EventSpec;
use super::Events;
use super::FixedGeomSolution;
use super::GaussLegendreWorkspace;
use super::GeometricMethod;
use super::Hit;
use super::OdeGeomError;
use super::Rate;
use super::evaluate;
use super::partitioned_ruth4_step;
use super::partitioned_verlet_step;
use std::cell::Cell;

/// Tolerances and hard work limits for adaptive geometric integration.
#[derive(Clone, Copy, Debug)]
pub struct AdaptiveGeomOptions {
    /// Relative componentwise local-error tolerance.
    pub rtol: f64,
    /// Non-negative absolute componentwise local-error tolerance. Zero asks
    /// for relative-only control, as `num_ode_dopri5` accepts too (#383).
    pub atol: f64,
    /// Initial trial step; zero selects one hundredth of the span.
    pub h0: f64,
    /// Minimum trial step, except a final clipped interval.
    pub h_min: f64,
    /// Maximum trial step (positive infinity is permitted).
    pub h_max: f64,
    /// Maximum attempted steps, including rejected steps.
    pub max_steps: usize,
    /// Maximum actual RHS callback invocations, including rejected trials.
    pub max_evaluations: usize,
}
impl Default for AdaptiveGeomOptions {
    fn default() -> Self {
        Self {
            rtol: 1e-8,
            atol: 1e-10,
            h0: 0.0,
            h_min: 1e-14,
            h_max: f64::INFINITY,
            max_steps: 100_000,
            max_evaluations: 10_000_000,
        }
    }
}
impl AdaptiveGeomOptions {
    pub(super) fn validate(self) -> Result<(), OdeGeomError> {
        if !self.rtol.is_finite()
            || self.rtol < 0.0
            || !self.atol.is_finite()
            || self.atol < 0.0
            // Both tolerances zero would only ever accept an exact step; the
            // dopri5 contract refuses the pair, and this matches it (#383).
            || (crate::kernels::exact_eq(self.rtol, 0.0)
                && crate::kernels::exact_eq(self.atol, 0.0))
            || !self.h0.is_finite()
            || self.h0 < 0.0
            || !self.h_min.is_finite()
            || self.h_min <= 0.0
            || self.h_max.is_nan()
            || self.h_max < self.h_min
            || self.max_steps == 0
            || self.max_evaluations == 0
        {
            return Err(OdeGeomError::Domain(
                "invalid adaptive tolerances, step bounds, or work limits".into(),
            ));
        }
        Ok(())
    }
}

pub(super) fn geometric_step(
    method: GeometricMethod,
    rhs: &mut Rate<'_>,
    t: f64,
    y: &[f64],
    h: f64,
) -> Result<Vec<f64>, OdeGeomError> {
    GeometricStepper::new(method)
        .step(rhs, t, y, h)
        .map(|(state, _)| state)
}

pub(super) enum GeometricStepper {
    Rk4,
    StormerVerlet,
    Ruth4,
    Gauss {
        stages: usize,
        workspace: GaussLegendreWorkspace,
    },
}

impl GeometricStepper {
    pub(super) fn new(method: GeometricMethod) -> Self {
        let stages = match method {
            | GeometricMethod::Rk4 => return Self::Rk4,
            | GeometricMethod::StormerVerlet => return Self::StormerVerlet,
            | GeometricMethod::Ruth4 => return Self::Ruth4,
            | GeometricMethod::ImplicitMidpoint => 1,
            | GeometricMethod::GaussLegendre4 => 2,
            | GeometricMethod::GaussLegendre6 => 3,
        };
        Self::Gauss {
            stages,
            workspace: GaussLegendreWorkspace::default(),
        }
    }

    pub(super) fn step(
        &mut self,
        rhs: &mut Rate<'_>,
        t: f64,
        y: &[f64],
        h: f64,
    ) -> Result<(Vec<f64>, usize), OdeGeomError> {
        match self {
            | Self::Rk4 => {
                let n = y.len();
                let k1 = evaluate(rhs, t, y, n)?;
                let point = |k: &[f64], fraction: f64| {
                    y.iter()
                        .zip(k)
                        .map(|(a, b)| a + fraction * h * b)
                        .collect::<Vec<_>>()
                };
                let k2 = evaluate(rhs, t + 0.5 * h, &point(&k1, 0.5), n)?;
                let k3 = evaluate(rhs, t + 0.5 * h, &point(&k2, 0.5), n)?;
                let k4 = evaluate(rhs, t + h, &point(&k3, 1.0), n)?;
                let out: Vec<f64> = (0..n)
                    .map(|i| y[i] + h / 6.0 * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]))
                    .collect();
                if out.iter().any(|x| !x.is_finite()) {
                    return Err(OdeGeomError::NotConverged);
                }
                Ok((out, 4))
            },
            | Self::StormerVerlet => partitioned_verlet_step(rhs, t, y, h),
            | Self::Ruth4 => partitioned_ruth4_step(rhs, t, y, h),
            | Self::Gauss { stages, workspace } => workspace.step(rhs, t, y, h, *stages),
        }
    }
}

const fn order(method: GeometricMethod) -> i32 {
    match method {
        | GeometricMethod::StormerVerlet | GeometricMethod::ImplicitMidpoint => 2,
        | GeometricMethod::GaussLegendre6 => 6,
        | _ => 4,
    }
}
fn hermite(
    y0: &[f64],
    y1: &[f64],
    f0: &[f64],
    f1: &[f64],
    h: f64,
    theta: f64,
) -> Vec<f64> {
    let t2 = theta * theta;
    let t3 = t2 * theta;
    (0..y0.len())
        .map(|i| {
            (2.0 * t3 - 3.0 * t2 + 1.0) * y0[i]
                + (t3 - 2.0 * t2 + theta) * h * f0[i]
                + (-2.0 * t3 + 3.0 * t2) * y1[i]
                + (t3 - t2) * h * f1[i]
        })
        .collect()
}
fn guard(
    events: &mut Events<'_>,
    index: usize,
    t: f64,
    y: &[f64],
    invalid: &Cell<bool>,
) -> Result<f64, OdeGeomError> {
    let value = events(index, t, y);
    if !value.is_finite() {
        invalid.set(true);
        return Err(OdeGeomError::Domain(
            "event callback returned a nonfinite value".into(),
        ));
    }
    Ok(value)
}
#[allow(
    clippy::too_many_arguments,
    reason = "solver/kernel signature matches mathematical parameterization"
)] // One accepted interval and its callback contracts.
fn append_segment(
    solution: &mut FixedGeomSolution,
    previous: &mut [f64],
    t1: f64,
    y1: Vec<f64>,
    f1: Vec<f64>,
    specs: &[EventSpec],
    events: &mut Events<'_>,
    invalid: &Cell<bool>,
) -> Result<bool, OdeGeomError> {
    let t0 = *solution.t.last().ok_or(OdeGeomError::NotConverged)?;
    let y0 = solution.y.last().ok_or(OdeGeomError::NotConverged)?;
    let f0 = solution.rates.last().ok_or(OdeGeomError::NotConverged)?;
    let h = t1 - t0;
    let mut hits = Vec::new();
    for (index, spec) in specs.iter().enumerate() {
        let g0 = previous[index];
        let g1 = guard(events, index, t1, &y1, invalid)?;
        let rising = g0 < 0.0 && g1 >= 0.0;
        let falling = g0 > 0.0 && g1 <= 0.0;
        if (spec.direction >= 0 && rising) || (spec.direction <= 0 && falling) {
            let (mut lo, mut hi) = (t0, t1);
            let mut hit_state = None;
            if !super::super::exact_eq(g1, 0.0) {
                for _ in 0..60 {
                    let mid = f64::midpoint(lo, hi);
                    if mid <= lo || mid >= hi {
                        // hi is the first representable time on the crossed side.
                        break;
                    }
                    let ym = hermite(y0, &y1, f0, &f1, h, (mid - t0) / h);
                    let gm = guard(events, index, mid, &ym, invalid)?;
                    if super::super::exact_eq(gm, 0.0) {
                        hi = mid;
                        hit_state = Some(ym);
                        break;
                    }
                    if gm.is_sign_positive() == g0.is_sign_positive() {
                        lo = mid;
                    } else {
                        hi = mid;
                        hit_state = Some(ym);
                    }
                }
            }
            hits.push(Hit {
                index,
                t: hi,
                y: hit_state.unwrap_or_else(|| y1.clone()),
            });
        }
        previous[index] = g1;
    }
    hits.sort_by(|a, b| a.t.total_cmp(&b.t));
    for hit in hits {
        let terminal = specs[hit.index].terminal;
        if terminal {
            // Differentiate the same continuous extension so terminal dense
            // output retains its endpoint derivatives without another RHS call.
            let derivative = if super::super::exact_eq(hit.t, t1) {
                f1
            } else {
                let theta = (hit.t - t0) / h;
                let t2 = theta * theta;
                (0..y0.len())
                    .map(|i| {
                        ((6.0 * t2 - 6.0 * theta) * y0[i] + (-6.0 * t2 + 6.0 * theta) * y1[i]) / h
                            + (3.0 * t2 - 4.0 * theta + 1.0) * f0[i]
                            + (3.0 * t2 - 2.0 * theta) * f1[i]
                    })
                    .collect()
            };
            solution.t.push(hit.t);
            solution.y.push(hit.y.clone());
            solution.rates.push(derivative);
            solution.hits.push(hit);
            return Ok(true);
        }
        solution.hits.push(hit);
    }
    solution.t.push(t1);
    solution.y.push(y1);
    solution.rates.push(f1);
    Ok(false)
}

/// Integrate the selected RK4 or geometric method forward using step doubling.
/// The finite interval uses `start <= end`.
///
/// The accepted state is two half steps of the requested method, without
/// extrapolation or method substitution. Both the endpoint estimate and the
/// midpoint defect of its cubic Hermite extension control acceptance. A trial
/// needs a representable time strictly between its endpoints. A bracketed event
/// between adjacent times is reported at the later timestamp. Adaptive
/// state-dependent step selection does not retain fixed-step symplecticity.
/// Gauss–Legendre trials reuse stage storage for the duration of the solve.
///
/// # Errors
/// Invalid inputs or callback outputs, exhausted attempts/evaluations, a
/// tolerance requiring a smaller step than `h_min`, an unsplittable time grid,
/// or failed implicit stages.
#[allow(
    clippy::too_many_arguments,
    reason = "solver/kernel signature matches mathematical parameterization"
)] // Stable problem/options/events boundary.
pub fn solve_adaptive_geometric(
    rhs: &mut Rate<'_>,
    y0: &[f64],
    span: (f64, f64),
    method: GeometricMethod,
    options: AdaptiveGeomOptions,
    specs: &[EventSpec],
    events: &mut Events<'_>,
    invalid_event: &Cell<bool>,
) -> Result<FixedGeomSolution, OdeGeomError> {
    options.validate()?;
    let (start, end) = span;
    if y0.is_empty() {
        return Err(OdeGeomError::Empty);
    }
    if !start.is_finite()
        || !end.is_finite()
        || end < start
        || !(end - start).is_finite()
        || y0.iter().any(|x| !x.is_finite())
        || specs.iter().any(|s| !matches!(s.direction, -1..=1))
    {
        return Err(OdeGeomError::Domain("invalid adaptive ODE problem".into()));
    }
    if matches!(
        method,
        GeometricMethod::StormerVerlet | GeometricMethod::Ruth4
    ) && !y0.len().is_multiple_of(2)
    {
        return Err(OdeGeomError::ShapeMismatch(
            "partitioned geometric state must have even length".into(),
        ));
    }
    let used = Cell::new(0usize);
    let exhausted = Cell::new(false);
    let mut counted = |t: f64, y: &[f64]| {
        if exhausted.get() || used.get() >= options.max_evaluations {
            exhausted.set(true);
            return vec![f64::NAN; y.len()];
        }
        used.set(used.get() + 1);
        rhs(t, y)
    };
    let r0 = evaluate(&mut counted, start, y0, y0.len())?;
    let mut solution = FixedGeomSolution {
        t: vec![start],
        y: vec![y0.to_vec()],
        rates: vec![r0],
        hits: Vec::new(),
        nfev: 0,
        rejected: 0,
    };
    let mut previous = Vec::with_capacity(specs.len());
    for (index, spec) in specs.iter().enumerate() {
        let g = guard(events, index, start, y0, invalid_event)?;
        previous.push(g);
        if super::super::exact_eq(g, 0.0) {
            solution.hits.push(Hit {
                index,
                t: start,
                y: y0.to_vec(),
            });
            if spec.terminal {
                solution.nfev = used.get();
                return Ok(solution);
            }
        }
    }
    let mut t = start;
    let mut y = y0.to_vec();
    let mut h = if options.h0 > 0.0 {
        options.h0
    } else {
        (end - start) / 100.0
    }
    .min(options.h_max)
    .max(options.h_min);
    let exponent = 1.0 / f64::from((order(method) + 1).min(4));
    let divisor = 2.0_f64.powi(order(method)) - 1.0;
    let mut stepper = GeometricStepper::new(method);
    let before_end = end.next_down();
    let mut tried_final = false;
    for _ in 0..options.max_steps {
        if t >= end {
            solution.nfev = used.get();
            return Ok(solution);
        }
        let remaining = end - t;
        h = h.min(remaining).min(options.h_max);
        if crate::kernels::exact_eq(t + h, t)
            || !h.is_finite()
            || (h < options.h_min && h < remaining)
        {
            return Err(OdeGeomError::NotConverged);
        }
        let mut next = if h >= remaining { end } else { t + h };
        if tried_final && super::super::exact_eq(next, end) {
            // Decreasing h may round to the same rejected endpoint.
            next = before_end;
        }
        if super::super::exact_eq(next, before_end) {
            // Do not strand a final interval with no representable midpoint.
            if remaining <= options.h_max && !tried_final {
                next = end;
            } else {
                next = next.next_down();
                if next - t < options.h_min {
                    return Err(OdeGeomError::NotConverged);
                }
            }
        }
        let mid = f64::midpoint(t, next);
        if mid <= t || mid >= next {
            return Err(OdeGeomError::NotConverged);
        }
        let width = next - t;
        let half = mid - t;
        tried_final |= super::super::exact_eq(next, end);
        let trial = (|| {
            let (coarse, _) = stepper.step(&mut counted, t, &y, width)?;
            let (middle, _) = stepper.step(&mut counted, t, &y, half)?;
            let (fine, _) = stepper.step(&mut counted, mid, &middle, next - mid)?;
            let fm = evaluate(&mut counted, mid, &middle, y.len())?;
            let ff = evaluate(&mut counted, next, &fine, y.len())?;
            Ok::<_, OdeGeomError>((coarse, middle, fine, fm, ff))
        })();
        if exhausted.get() {
            return Err(OdeGeomError::NotConverged);
        }
        let (coarse, middle, fine, fm, ff) = match trial {
            | Ok(values) => values,
            | Err(OdeGeomError::NotConverged | OdeGeomError::Singular) => {
                solution.rejected += 1;
                h *= 0.5;
                continue;
            },
            | Err(error) => return Err(error),
        };
        let f0 = solution.rates.last().ok_or(OdeGeomError::NotConverged)?;
        let dense_mid = hermite(&y, &fine, f0, &ff, width, half / width);
        let mut error = 0.0_f64;
        for i in 0..y.len() {
            let scale =
                options.atol + options.rtol * y[i].abs().max(fine[i].abs()).max(middle[i].abs());
            error = error
                .max(((fine[i] - coarse[i]) / divisor / scale).abs())
                .max(((middle[i] - dense_mid[i]) / scale).abs());
        }
        if !error.is_finite() {
            return Err(OdeGeomError::NotConverged);
        }
        if error <= 1.0 {
            if append_segment(
                &mut solution,
                &mut previous,
                mid,
                middle,
                fm,
                specs,
                events,
                invalid_event,
            )? || append_segment(
                &mut solution,
                &mut previous,
                next,
                fine.clone(),
                ff,
                specs,
                events,
                invalid_event,
            )? {
                solution.nfev = used.get();
                return Ok(solution);
            }
            t = next;
            y = fine;
            tried_final = false;
            h *= if super::super::exact_eq(error, 0.0) {
                3.0
            } else {
                (0.9 * error.powf(-exponent)).clamp(0.2, 3.0)
            };
        } else {
            solution.rejected += 1;
            h *= (0.9 * error.powf(-exponent)).clamp(0.1, 0.8);
        }
    }
    if t >= end {
        solution.nfev = used.get();
        Ok(solution)
    } else {
        Err(OdeGeomError::NotConverged)
    }
}

/// Forward geometric ODE solver supporting both fixed and adaptive step sizes
/// via [`OdeStepMode`](crate::kernels::ode::OdeStepMode).
///
/// # Errors
/// As [`solve_fixed_geometric`](super::solve_fixed_geometric) and
/// [`solve_adaptive_geometric`].
#[allow(
    clippy::too_many_arguments,
    reason = "solver/kernel signature matches mathematical parameterization"
)]
pub fn solve_geometric(
    rhs: &mut Rate<'_>,
    y0: &[f64],
    span: (f64, f64),
    method: GeometricMethod,
    step_mode: crate::kernels::ode::OdeStepMode,
    specs: &[EventSpec],
    events: &mut Events<'_>,
    invalid_event: &Cell<bool>,
) -> Result<FixedGeomSolution, OdeGeomError> {
    match step_mode {
        | crate::kernels::ode::OdeStepMode::Fixed { dt } => {
            if !dt.is_finite() || dt <= 0.0 || !span.0.is_finite() || !span.1.is_finite() {
                return Err(OdeGeomError::Domain("invalid fixed step size dt".into()));
            }
            let steps = ((span.1 - span.0).abs() / dt).ceil().max(1.0) as usize;
            super::solve_fixed_geometric(
                rhs,
                y0,
                span,
                steps,
                method,
                None,
                specs,
                events,
                invalid_event,
            )
        },
        | crate::kernels::ode::OdeStepMode::Adaptive {
            rtol,
            atol,
            dt_init,
            dt_min,
            dt_max,
            max_steps,
        } => {
            let options = AdaptiveGeomOptions {
                rtol,
                atol,
                h0: dt_init.unwrap_or(0.0),
                h_min: dt_min.unwrap_or(1e-14),
                h_max: dt_max.unwrap_or(f64::INFINITY),
                max_steps,
                max_evaluations: max_steps.saturating_mul(100),
            };
            solve_adaptive_geometric(rhs, y0, span, method, options, specs, events, invalid_event)
        },
    }
}

#[cfg(test)]
mod tests {
    use std::cell::Cell;

    use super::AdaptiveGeomOptions;
    use super::GeometricMethod;
    use super::OdeGeomError;
    use super::solve_adaptive_geometric;

    #[test]
    fn h_min_at_least_span_errors_instead_of_subdividing_below_h_min() {
        let mut rhs = |_t: f64, y: &[f64]| vec![-y[0]];
        let mut events = |_idx: usize, _t: f64, _y: &[f64]| 1.0;
        let invalid = Cell::new(false);
        for h_min in [0.9, 1.0, 2.0] {
            let options = AdaptiveGeomOptions {
                rtol: 1e-12,
                atol: 1e-12,
                h0: 0.1,
                h_min,
                h_max: 10.0,
                max_steps: 100_000,
                max_evaluations: 1_000_000,
            };
            let err = solve_adaptive_geometric(
                &mut rhs,
                &[1.0],
                (0.0, 1.0),
                GeometricMethod::Rk4,
                options,
                &[],
                &mut events,
                &invalid,
            )
            .unwrap_err();
            assert!(
                matches!(err, OdeGeomError::NotConverged),
                "expected NotConverged for h_min={h_min}, got {err:?}"
            );
        }
    }
}
