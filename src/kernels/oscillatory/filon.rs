//! Reusable Filon–Legendre transforms for nonuniform frequency sweeps.
//!
//! Prepare a piecewise polynomial approximation of a complex amplitude once,
//! then integrate it against `exp(i ω x)` at any number of real frequencies.
//! Preparation uses a **band-wide** discrepancy estimate. The zero-frequency
//! limit, the transition region of the spherical Bessel moments and the
//! large-frequency endpoint expansion use the same polynomial data.
//!
//! The derivation and numerical limitations are in `docs/FILON.md`.

mod accumulate;
mod moments;
mod spectral;

use std::cmp::Ordering;
use std::collections::BinaryHeap;

use num_complex::Complex64;

use super::Interval;
use super::Oscillatory;
use crate::cancellation;
use crate::kernels::exact_eq;
use crate::kernels::par::try_map_indexed;
use accumulate::Accumulator;
use accumulate::Component;
use spectral::Grid;
use spectral::Model;

/// Preparation controls for a [`FilonPlan`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FilonOptions {
    /// Positive absolute tolerance for the entire requested frequency band.
    pub abs_tol: f64,
    /// Lower bound on `|ω|` in radians per unit of the integration variable.
    /// The default of zero includes the ordinary, nonoscillatory integral.
    pub min_frequency: f64,
    /// Degree of the lower interpolant, between 2 and 128. The retained
    /// polynomial has degree `2 * coarse_degree + 1`.
    pub coarse_degree: usize,
    /// Maximum final number of panels, including the initial partition.
    pub max_panels: usize,
}

impl Default for FilonOptions {
    fn default() -> Self {
        Self {
            abs_tol: 1e-10,
            min_frequency: 0.0,
            coarse_degree: 10,
            max_panels: 4096,
        }
    }
}

/// Work and accuracy diagnostics for a successfully prepared transform.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FilonReport {
    /// Number of retained subintervals.
    pub panels: usize,
    /// Total amplitude evaluations, including discarded parent interpolants.
    pub evaluations: usize,
    /// Sum of the local indicators at the bottom of the frequency band.
    /// This is a sampled estimate, not a rigorous enclosure of the true error.
    pub estimated_error: f64,
    /// Contribution of floating-point noise estimates to `estimated_error`.
    pub roundoff: f64,
}

#[derive(Debug)]
struct Panel {
    segment: usize,
    interval: Interval,
    endpoints: [Complex64; 2],
    model: Model,
    error: f64,
    noise: f64,
    priority: f64,
}

impl Panel {
    fn update(
        &self,
        error: &mut Component,
        noise: &mut Component,
        sign: f64,
    ) {
        let factors = self.model.integral_factors();
        error.add(sign * self.error, &factors, &[]);
        noise.add(sign * self.noise, &factors, &[]);
    }
}

impl Ord for Panel {
    fn cmp(
        &self,
        other: &Self,
    ) -> Ordering {
        self.priority
            .total_cmp(&other.priority)
            .then_with(|| other.interval.start.total_cmp(&self.interval.start))
    }
}

impl PartialOrd for Panel {
    fn partial_cmp(
        &self,
        other: &Self,
    ) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for Panel {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for Panel {}

/// An immutable, reusable approximation of `∫ f(x) exp(i ω x) dx`.
///
/// Each amplitude is sampled only during preparation. Two Legendre–Gauss–
/// Lobatto interpolants on each interval measure the discrepancy. Two
/// integrations by parts exploit agreement at the endpoints for high
/// frequencies. An unresolved feature missed by both grids can defeat
/// the estimate. Use [`Self::piecewise`] for known jumps or sharp transitions.
///
/// ```
/// use num_complex::Complex64;
/// use rssn::kernels::oscillatory::filon::FilonOptions;
/// use rssn::kernels::oscillatory::filon::FilonPlan;
///
/// let plan = FilonPlan::new(
///     &|x| Complex64::new(1.0 - x * x, 0.0),
///     [-1.0, 1.0],
///     FilonOptions::default(),
/// )?;
/// let values = plan.evaluate_many(&[0.0, -20.0, 20.0, 1e8])?;
/// assert!((values[0].re - 4.0 / 3.0).abs() < 1e-11);
/// assert!((values[1].re - values[2].re).abs() < 1e-11);
/// # Ok::<(), String>(())
/// ```
#[derive(Debug)]
pub struct FilonPlan {
    panels: Vec<Panel>,
    orientation: f64,
    min_frequency: f64,
    report: FilonReport,
}

impl FilonPlan {
    /// Retained panel and spectral allocations charged to session handles.
    pub(crate) fn heap_bytes(&self) -> usize {
        self.panels.capacity() * size_of::<Panel>()
            + self
                .panels
                .iter()
                .map(|panel| {
                    (panel.model.coefficients.capacity() + panel.model.derivative.capacity())
                        * size_of::<Complex64>()
                })
                .sum::<usize>()
    }

    /// Prepare a transform of a continuous finite amplitude on an oriented
    /// interval. Equal bounds give zero without sampling.
    ///
    /// # Errors
    /// See [`Self::piecewise`].
    pub fn new(
        amplitude: &dyn Fn(f64) -> Complex64,
        bounds: [f64; 2],
        options: FilonOptions,
    ) -> Result<Self, String> {
        Self::piecewise(&|_, x| amplitude(x), bounds, &[], options)
    }

    /// Prepare a transform of a piecewise smooth amplitude.
    ///
    /// Breakpoints must be strictly increasing and interior, including for
    /// reversed bounds. The first argument to `amplitude` is the zero-based
    /// segment index in increasing coordinate order. The two calls at a
    /// breakpoint can return distinct one-sided limits. Adaptive subdivision
    /// preserves that index and reuses shared endpoint samples.
    ///
    /// # Errors
    /// Invalid controls, bounds or partition, nonfinite samples or estimates,
    /// failed node generation, insufficient floating-point resolution, panel
    /// allocation or work limits, or cancellation. No partial transform is returned.
    pub fn piecewise(
        amplitude: &dyn Fn(usize, f64) -> Complex64,
        bounds: [f64; 2],
        breakpoints: &[f64],
        options: FilonOptions,
    ) -> Result<Self, String> {
        let [a, b] = bounds;
        if !a.is_finite()
            || !b.is_finite()
            || !options.abs_tol.is_finite()
            || options.abs_tol <= 0.0
            || !options.min_frequency.is_finite()
            || options.min_frequency < 0.0
            || !(2..=128).contains(&options.coarse_degree)
            || options.max_panels == 0
        {
            return Err("Filon requires finite bounds, positive absolute tolerance, finite nonnegative minimum frequency, coarse degree 2..=128 and a positive panel budget".into());
        }
        let lo = a.min(b);
        let hi = a.max(b);
        let mut previous = lo;
        for &x in breakpoints {
            if !(x > previous && x < hi) {
                return Err("Filon breakpoints must be strictly increasing and interior".into());
            }
            previous = x;
        }
        if breakpoints.len() >= options.max_panels {
            return Err("Filon initial partition exceeds the panel budget".into());
        }
        let mut plan = Self {
            panels: Vec::new(),
            orientation: Interval::new(a, b).orientation(),
            min_frequency: options.min_frequency,
            report: FilonReport {
                panels: 0,
                evaluations: 0,
                estimated_error: 0.0,
                roundoff: 0.0,
            },
        };
        if exact_eq(a, b) {
            return Ok(plan);
        }

        checkpoint()?;
        let coarse = Grid::new(options.coarse_degree)?;
        let fine = Grid::new(2 * options.coarse_degree + 1)?;
        let mut sample = |segment, x| {
            if plan.report.evaluations.is_multiple_of(32) {
                checkpoint()?;
            }
            plan.report.evaluations = plan
                .report
                .evaluations
                .checked_add(1)
                .ok_or("Filon evaluation count overflows")?;
            let value = amplitude(segment, x);
            if value.is_finite() {
                Ok(value)
            } else {
                Err(format!(
                    "nonfinite Filon sample at x={x} in segment {segment}"
                ))
            }
        };
        let build =
            |segment,
             start,
             end,
             endpoints,
             sample: &mut dyn FnMut(usize, f64) -> Result<Complex64, String>| {
                checkpoint()?;
                let interval = Interval::new(start, end);
                let model = Model::fit(&coarse, &fine, interval, endpoints, &mut |x| {
                    sample(segment, x)
                })?;
                let z = model.scaled_frequency(options.min_frequency)?;
                let (error, noise) = model.indicator(z.abs());
                // Keep the heap ordered even below the subnormal lattice.
                let priority = error.log2()
                    + model
                        .integral_factors()
                        .iter()
                        .map(|x| x.log2())
                        .sum::<f64>();
                Ok::<_, String>(Panel {
                    segment,
                    interval,
                    endpoints,
                    model,
                    error,
                    noise,
                    priority,
                })
            };
        let mut heap = BinaryHeap::new();
        let mut error = Component::default();
        let mut noise = Component::default();
        let mut start = lo;
        for (segment, end) in breakpoints.iter().copied().chain([hi]).enumerate() {
            heap.try_reserve(1)
                .map_err(|_| "Filon partition allocation failed")?;
            let endpoints = [sample(segment, start)?, sample(segment, end)?];
            let panel = build(segment, start, end, endpoints, &mut sample)?;
            panel.update(&mut error, &mut noise, 1.0);
            heap.push(panel);
            start = end;
        }
        loop {
            // Removing a dominant parent can expose contributions many
            // orders of magnitude smaller than the running total. Confirm
            // convergence with a fresh sum of the positive leaf indicators.
            if error.estimate()? <= options.abs_tol {
                error = Component::default();
                noise = Component::default();
                for leaf in &heap {
                    leaf.update(&mut error, &mut noise, 1.0);
                }
            }
            let estimate = error.estimate()?;
            if !estimate.is_finite() || estimate < 0.0 || !noise.estimate()?.is_finite() {
                return Err("Filon accumulated error is not representable".into());
            }
            if estimate <= options.abs_tol {
                break;
            }
            if heap.len() >= options.max_panels {
                return Err(format!(
                    "Filon panel budget exhausted at {} panels (estimated error {estimate:e}, roundoff {:e})",
                    heap.len(),
                    noise.estimate()?
                ));
            }
            heap.try_reserve(1)
                .map_err(|_| "Filon partition allocation failed")?;
            let parent = heap.pop().ok_or("missing Filon panel")?;
            let segment = parent.segment;
            let a = parent.interval.start;
            let b = parent.interval.end;
            let mid = f64::midpoint(a, b);
            if !(mid > a && mid < b) {
                return Err("Filon panel can no longer be bisected".into());
            }
            let center = match parent.model.center {
                | Some(value) => value,
                | None => sample(segment, mid)?,
            };
            parent.update(&mut error, &mut noise, -1.0);
            for (left, right, edges) in [
                (a, mid, [parent.endpoints[0], center]),
                (mid, b, [center, parent.endpoints[1]]),
            ] {
                let child = build(segment, left, right, edges, &mut sample)?;
                child.update(&mut error, &mut noise, 1.0);
                heap.push(child);
            }
        }
        plan.panels = heap.into_vec();
        plan.panels
            .sort_unstable_by(|a, b| a.interval.start.total_cmp(&b.interval.start));
        plan.report.panels = plan.panels.len();
        plan.report.estimated_error = error.estimate()?;
        plan.report.roundoff = noise.estimate()?;
        Ok(plan)
    }

    /// Preparation diagnostics, independent of the number of queries.
    #[must_use]
    pub const fn report(&self) -> FilonReport {
        self.report
    }

    /// Integrate the prepared approximation at one angular frequency.
    ///
    /// # Errors
    /// A nonfinite or out-of-band frequency, unrepresentable phase products,
    /// moments or results, or cancellation.
    pub fn evaluate(
        &self,
        omega: f64,
    ) -> Result<Oscillatory, String> {
        if !omega.is_finite() || omega.abs() < self.min_frequency {
            return Err(format!(
                "Filon requires finite |ω| >= {}",
                self.min_frequency
            ));
        }
        let mut sum = Accumulator::default();
        let mut error = Component::default();
        let mut carry = None;
        let mut scratch = Vec::new();
        for panel in &self.panels {
            checkpoint()?;
            let z = panel.model.scaled_frequency(omega)?;
            error.add(
                panel.model.indicator(z.abs()).0,
                &panel.model.integral_factors(),
                &[],
            );
            let interval = panel.interval;
            let (previous, left) = match carry.take() {
                | Some(pair) => pair,
                | None => (Complex64::ZERO, moments::phase(omega, interval.start)?),
            };
            if z.abs() >= panel.model.degree() as f64 {
                // In a run of oscillatory panels, adjacent endpoint values
                // cancel *before* any phase multiplication or division.
                moments::boundary(&mut sum, previous, panel.endpoints[0], left, omega)?;
                let right = moments::phase(omega, interval.end)?;
                carry = Some((panel.endpoints[1], right));
                moments::large(&mut sum, &panel.model, omega, z, left, right)?;
            } else {
                if previous != Complex64::ZERO {
                    moments::boundary(&mut sum, previous, Complex64::ZERO, left, omega)?;
                }
                moments::small(&mut sum, &panel.model, z, left, &mut scratch)?;
            }
        }
        if let Some((value, phase)) = carry {
            moments::boundary(&mut sum, value, Complex64::ZERO, phase, omega)?;
        }
        let sum = sum.finish()?;
        let value = Oscillatory {
            re: sum.re * self.orientation,
            im: sum.im * self.orientation,
            error: error.estimate()?,
        };
        if value.re.is_finite() && value.im.is_finite() && value.error.is_finite() {
            Ok(value)
        } else {
            Err("Filon integral is not representable".into())
        }
    }

    /// Evaluate an arbitrary frequency list in input order. Repetitions and
    /// either sign are allowed. Parallel workers inherit cancellation.
    ///
    /// # Errors
    /// As in [`Self::evaluate`]. Reports the first failed input index.
    pub fn evaluate_many(
        &self,
        frequencies: &[f64],
    ) -> Result<Vec<Oscillatory>, String> {
        try_map_indexed(frequencies.len(), 4, |i| {
            self.evaluate(frequencies[i])
                .map_err(|error| format!("Filon frequency index {i}: {error}"))
        })
    }
}

fn checkpoint() -> Result<(), String> {
    cancellation::checkpoint().map_err(|error| error.to_string())
}
