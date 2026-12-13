//! Simultaneous stochastic Lanczos quadrature with signed deterministic
//! projection errors and an invertible, trace-dependent exponential bound.

use super::Estimate;
use super::Function;
use super::Options;
use super::Target;
use super::lanczos::validate;
use super::quadratic_forms;
use crate::kernels::dense::DenseError;
use crate::kernels::par::try_map_indexed;
use crate::kernels::random::Rng;

/// One trace, with separate tolerances for projection and sampling.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TraceTarget {
    /// Shifted function and absolute tolerance for each quadratic form.
    pub probe: Target,
    /// Requested absolute radius for the trace, including projection error.
    pub tolerance: f64,
}

/// Common controls for simultaneous trace estimation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sampling {
    /// Caller-supplied upper bound on the spectrum of A before shifting.
    pub upper_bound: f64,
    /// Seed of the reproducible xoshiro256++ probe stream.
    pub seed: u64,
    /// Maximum probes per group, also the first stopping checkpoint.
    /// Use one to minimize simultaneous Lanczos workspaces.
    pub batch_size: usize,
    /// Total number of probes available. Must be positive.
    pub max_probes: usize,
    /// Probability budget in `(0,1)`, shared across targets and checkpoints.
    pub failure_probability: f64,
}

/// Trace estimate with separately reported uncertainty sources.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TraceEstimate {
    /// Midpoint of the enclosure for the exact probe average.
    pub value: f64,
    /// Absolute error radius due to projecting the quadratic forms.
    pub projection_radius: f64,
    /// Additional absolute radius for stochastic sampling.
    pub sampling_radius: f64,
    /// Whether the sum of the two radii met the requested tolerance.
    pub converged: bool,
}

/// Results at the first successful checkpoint or at the probe limit.
#[derive(Clone, Debug, PartialEq)]
pub struct TraceBatch {
    /// Estimates in input order. Inspect each convergence flag when the
    /// probe budget was exhausted.
    pub results: Vec<TraceEstimate>,
    /// Total number of probes, shared across all functions and shifts.
    pub probes: usize,
    /// Total unshifted operator applications across probes.
    pub matvecs: usize,
}

struct Accumulator {
    // Every Rademacher vector has squared length n.
    lower: f64,
    upper: f64,
    spread: f64,
    slack: f64,
    mean_low: f64,
    mean_high: f64,
}

impl Accumulator {
    fn new(
        request: TraceTarget,
        n: usize,
        floor: f64,
        ceiling: f64,
    ) -> Result<Self, DenseError> {
        if !request.tolerance.is_finite() {
            return Err(DenseError::NonFinite);
        }
        if request.tolerance <= 0.0 {
            return Err(DenseError::Shape);
        }
        let target = request.probe;
        if !(ceiling + target.shift).is_finite() {
            return Err(DenseError::NoConvergence);
        }
        let left = target.function.value(floor + target.shift);
        let right = target.function.value(ceiling + target.shift);
        let lower = n as f64 * left.min(right);
        let upper = n as f64 * left.max(right);
        if !(upper - lower).is_finite() {
            return Err(DenseError::NoConvergence);
        }
        let mut scale = lower.abs().max(upper.abs());
        if matches!(target.function, Function::Log) {
            // A relative perturbation of lambda gives an absolute
            // perturbation of log(lambda), including near lambda = 1.
            scale = scale.max(n as f64);
        }
        Ok(Self {
            lower,
            upper,
            spread: (right - left).abs(),
            slack: 64.0 * f64::EPSILON * scale,
            mean_low: 0.0,
            mean_high: 0.0,
        })
    }

    fn observe(
        &mut self,
        estimate: Estimate<f64>,
        function: Function,
        count: usize,
    ) -> Result<(), DenseError> {
        // For each realized probe, the direction of the Gauss error is
        // fixed by the sign of the resolvent measure. Intersect the
        // resulting enclosure with the spectral range before averaging.
        let value = estimate.value;
        let error = estimate.error_estimate;
        let (low, high) = match function {
            | Function::Power(p) if p < 0.0 => (value, value + error),
            | _ => (value - error, value),
        };
        if low - self.upper > self.slack || self.lower - high > self.slack {
            return Err(DenseError::Singular);
        }
        let lo = low.clamp(self.lower, self.upper);
        let hi = high.clamp(self.lower, self.upper);
        self.mean_low += (lo - self.mean_low) / count as f64;
        self.mean_high += (hi - self.mean_high) / count as f64;
        Ok(())
    }

    fn report(
        &self,
        rate: f64,
        tolerance: f64,
    ) -> TraceEstimate {
        let low = self.mean_low.clamp(self.lower, self.upper);
        let high = self.mean_high.clamp(self.lower, self.upper);
        let value = f64::midpoint(low, high);
        let projection_radius = (value - low).abs().max((high - value).abs());
        let h = self.spread * rate;
        let sampling_radius = margin(low - self.lower, h).max(margin(self.upper - high, h));
        TraceEstimate {
            value,
            projection_radius,
            sampling_radius,
            converged: projection_radius + sampling_radius <= tolerance,
        }
    }
}

// Invert x <= y + 2 sqrt(h y) + 2h, y >= 0. When x > 2h,
// y >= (sqrt(x-h) - sqrt(h))^2 = x - 2 sqrt(h(x-h)).
fn margin(
    x: f64,
    h: f64,
) -> f64 {
    if x <= 2.0 * h {
        x
    } else {
        2.0 * h.sqrt() * (x - h).sqrt()
    }
}

fn probe(
    mut rng: Rng,
    n: usize,
) -> Vec<f64> {
    let mut vector = vec![0.0; n];
    for chunk in vector.chunks_mut(64) {
        let mut word = rng.next_u64();
        for entry in chunk {
            *entry = if word & 1 == 0 { -1.0 } else { 1.0 };
            word >>= 1;
        }
    }
    vector
}

/// Estimate `trace(f(A+sI))` using shared Rademacher probes and [`quadratic_forms`].
///
/// For [`Function::Log`] the trace is `log(det(A+sI))`. The unshifted
/// symmetric operator must have spectrum in
/// `[options.lower_bound, sampling.upper_bound]`. The callback must obey
/// [`super::actions`]'s overwrite contract and permit concurrent calls.
///
/// The first checkpoint uses `batch_size` probes. The cumulative count
/// then doubles, capped at `max_probes`. There are at most `batch_size`
/// concurrent workspaces. Streams use [`Rng::jump`] in probe order and
/// results are folded in that order, independent of worker scheduling.
/// The seed gives reproducibility. The probability statement assumes ideal
/// independent signs, exact arithmetic and valid spectral bounds. It is
/// not a worst-case guarantee for a particular pseudorandom stream.
///
/// ## Simultaneous coverage
///
/// Write `G=f(A+sI)`, with spectrum in `[l,u]`, and `L=u-l`.
/// For `B=G-lI` and a sign vector z, a Gaussian auxiliary vector g gives
///
/// ```text
/// E_z exp(t zᵀBz) = E_g E_z exp(sqrt(2t) zᵀ sqrt(B) g)
///                 <= E_g exp(t gᵀBg) = det(I-2tB)^(-1/2).
/// ```
///
/// The inequality follows from `cosh(x) <= exp(x²/2)`. Expanding the log
/// for `0 < 2tL < 1` and using `tr(B²) <= L tr(B)` bounds the centered
/// log moment by `t² L tr(B)/(1-2tL)`. The exponential Markov bound for N
/// probes then gives `x <= y + 2 sqrt(h y) + 2h`, where x is the sample
/// mean for B, `y = tr(B)` and `h = L log(1/p)/N`, except with probability p.
/// Invert this inequality at the lower end of the deterministic sample
/// enclosure. Applying it also to `uI-G` gives the other endpoint.
///
/// With q requests, each tail at checkpoint j (starting at 1) spends
/// `failure_probability / (2 q j(j+1))`. The union bound covers every
/// request and every stopping checkpoint, even with shared probes.
///
/// # Errors
/// As for [`quadratic_forms`]. Invalid sampling controls or a zero
/// dimension give [`DenseError::Shape`]. A detected spectral inconsistency
/// gives [`DenseError::Singular`]. Reaching the sampling limit is reported
/// in [`TraceEstimate::converged`], distinct from a failed Lanczos solve.
pub fn traces(
    apply: impl Fn(&[f64], &mut [f64]) + Sync,
    dimension: usize,
    targets: &[TraceTarget],
    options: Options,
    sampling: Sampling,
) -> Result<TraceBatch, DenseError> {
    crate::cancellation::checkpoint()?;
    if !sampling.upper_bound.is_finite() || !sampling.failure_probability.is_finite() {
        return Err(DenseError::NonFinite);
    }
    let size = sampling.batch_size.min(sampling.max_probes);
    if dimension == 0
        || size == 0
        || sampling.upper_bound < options.lower_bound
        || sampling.failure_probability <= 0.0
        || sampling.failure_probability >= 1.0
        || std::alloc::Layout::array::<f64>(dimension).is_err()
        || std::alloc::Layout::array::<Rng>(size).is_err()
    {
        return Err(DenseError::Shape);
    }
    let requests: Vec<_> = targets.iter().map(|t| t.probe).collect();
    validate(&[], &requests, options)?;
    let mut sums = targets
        .iter()
        .map(|&target| {
            Accumulator::new(target, dimension, options.lower_bound, sampling.upper_bound)
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut stream = Rng::new(sampling.seed);
    let mut count = 0_usize;
    let mut matvecs = 0_usize;
    let mut checkpoint = size;
    let mut stage = 1.0_f64;
    let base = (2.0 * targets.len() as f64).ln() - sampling.failure_probability.ln();
    loop {
        while count < checkpoint {
            let group = size.min(checkpoint.saturating_sub(count));
            let mut streams = Vec::with_capacity(group);
            for _ in 0..group {
                crate::cancellation::checkpoint()?;
                streams.push(stream.clone());
                stream.jump();
            }
            let batches = try_map_indexed(group, 2, |index| {
                crate::cancellation::checkpoint()?;
                let rng = streams.get(index).ok_or(DenseError::Shape)?.clone();
                quadratic_forms(&apply, &probe(rng, dimension), &requests, options)
            })?;
            for batch in batches {
                count = count.checked_add(1).ok_or(DenseError::Shape)?;
                matvecs = matvecs
                    .checked_add(batch.matvecs)
                    .ok_or(DenseError::Shape)?;
                for ((sum, request), estimate) in sums.iter_mut().zip(&requests).zip(batch.results)
                {
                    sum.observe(estimate, request.function, count)?;
                }
            }
        }
        let rate = (base + stage.ln() + stage.ln_1p()) / count as f64;
        let results: Vec<_> = sums
            .iter()
            .zip(targets)
            .map(|(sum, target)| sum.report(rate, target.tolerance))
            .collect();
        if count == sampling.max_probes || results.iter().all(|result| result.converged) {
            return Ok(TraceBatch {
                results,
                probes: count,
                matvecs,
            });
        }
        stage += 1.0;
        checkpoint = checkpoint.saturating_mul(2).min(sampling.max_probes);
    }
}
