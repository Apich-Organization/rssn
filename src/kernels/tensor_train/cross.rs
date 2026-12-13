//! Bidirectional, witness-enriched TT-cross for a black-box tensor.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::single_call_fn,
    reason = "frontier offsets are bounded by checked panel extents and validated TT ranks; individual sweep stages are separate for review"
)]

mod panel;
mod sweep;
#[cfg(test)]
mod tests;
mod workspace;

use super::TensorTrain;
use super::TrainCore;
use super::TrainError;
use super::allocate;
use super::size;
use crate::cancellation::Cancelled;
use crate::cancellation::checkpoint;
use crate::kernels::par;
use crate::kernels::random::Rng;

/// Search and validation limits for [`tt_cross`].
#[derive(Clone, Copy, Debug)]
pub struct CrossOptions {
    /// Maximum interpolation rank per bond. Must be positive.
    pub max_rank: usize,
    /// Maximum number of backward/forward sweep pairs. Must be positive.
    pub max_sweeps: usize,
    /// Number of extra full-grid paths per pair, projected at every cut.
    /// Must be positive. Failed checks are remembered separately.
    pub enrichment: usize,
    /// Number of fresh validation draws per pair. Must be positive.
    /// A grid of at most this many entries is checked exhaustively.
    pub validation_samples: usize,
    /// Pointwise threshold `absolute_tolerance + relative_tolerance * |reference|`.
    pub absolute_tolerance: f64,
    /// Relative term in the pointwise validation threshold.
    pub relative_tolerance: f64,
    /// Maximum total callback invocations, including validation and duplicates.
    pub max_evaluations: usize,
    /// Conservative logical budget for indices, panel buffers, retained cores
    /// and orthogonalization arrays. Excludes allocator overhead, per-worker
    /// temporaries, callback storage and external SVD backend scratch.
    pub max_workspace_bytes: usize,
    /// Reproducible stream seed for exploration and validation.
    pub seed: u64,
}

impl Default for CrossOptions {
    fn default() -> Self {
        Self {
            max_rank: 32,
            max_sweeps: 8,
            enrichment: 4,
            validation_samples: 256,
            absolute_tolerance: 1e-12,
            relative_tolerance: 1e-8,
            max_evaluations: 10_000_000,
            max_workspace_bytes: 256 * 1024 * 1024,
            seed: 0,
        }
    }
}

/// Reason for ending a completed TT-cross search.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrossStop {
    /// Every entry passed the pointwise check, or a one-mode grid was copied.
    Exhaustive,
    /// All draws and retained witnesses passed. Unseen entries can still fail.
    Sampled,
    /// At least one check failed on the last allowed sweep pair.
    SweepLimit,
}

/// Final TT-cross approximation and diagnostics for its construction.
#[derive(Clone, Debug)]
pub struct CrossReport {
    /// The interpolant. Its TT truncation error concerns the supplied cores
    /// only. Inspect [`Self::stop`] for agreement with the black box.
    pub train: TensorTrain,
    /// Outcome of the last validation.
    pub stop: CrossStop,
    /// Completed pairs of directional sweeps.
    pub sweeps: usize,
    /// Total callback calls, including duplicates.
    pub evaluations: usize,
    /// Fresh draws (with replacement) or full enumeration on the last pass.
    pub checked: usize,
    /// Additional cached witnesses checked on the last pass.
    pub replayed: usize,
    /// Extra probes at a nonzero forward panel residual (zero or one).
    pub panel_checks: usize,
    /// Checks of distinct caller-supplied anchors outside exhaustive validation.
    pub anchor_checks: usize,
    /// Violations among all checks in the last pair, including repeated draws.
    pub violations: usize,
    /// Largest observed absolute error in the last validation.
    pub max_abs_error: f64,
    /// A multi-index attaining [`Self::max_abs_error`].
    pub worst_index: Vec<usize>,
    /// Forward panels still above their local pivot threshold at the rank cap.
    pub capped_bonds: usize,
    /// Maximum final pivot residual divided by the peak sample magnitude,
    /// over forward panels of the last pair. Zero for all-zero panels.
    pub max_panel_defect: f64,
    /// Absolute error envelope over all forward panel samples before
    /// orthogonalization. It propagates row defects through the absolute
    /// interpolation coefficients. Excludes arithmetic roundoff and unseen
    /// grid points. `None` if the estimate exceeded the floating-point range.
    pub forward_error_estimate: Option<f64>,
    /// Number of volume-improving row exchanges in the last pair.
    pub exchanges: usize,
    sweep_limit: usize,
}

impl CrossReport {
    /// One-sided upper confidence limit on the fraction of grid entries violating
    /// the pointwise threshold. Requires conditionally independent uniform draws
    /// from a fixed tensor. A fixed pseudorandom seed alone gives no such guarantee.
    ///
    /// For an interpolant with violation mass `p`, the probability of missing
    /// every violation in `m` draws is `(1-p)^m`. A union bound over the allowed
    /// sweep pairs accommodates adaptive stopping and reuse of old witnesses.
    /// This does not bound the error magnitude or any norm of the tensor.
    ///
    /// Returns `None` if `risk` is outside (0, 1) or validation failed.
    #[must_use]
    pub fn violation_fraction_bound(
        &self,
        risk: f64,
    ) -> Option<f64> {
        if !(risk > 0.0 && risk < 1.0) {
            return None;
        }
        match self.stop {
            | CrossStop::Exhaustive => Some(0.0),
            | CrossStop::SweepLimit => None,
            | CrossStop::Sampled => {
                let log_risk = risk.ln() - (self.sweep_limit as f64).ln();
                Some(-(log_risk / self.checked as f64).exp_m1())
            },
        }
    }
}

/// Errors encountered during TT-cross sampling, interpolation or compression.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CrossError {
    /// Invalid shape/options, arithmetic overflow or orthogonalization failure.
    Train(TrainError),
    /// Supplied anchor at this zero-based position has the wrong length or lies
    /// outside the grid.
    InvalidAnchor(usize),
    /// The callback returned an infinity or NaN at this grid point.
    NonFinite(Vec<usize>),
    /// The entire next panel or validation batch would exceed the call limit.
    Budget {
        /// Invocations already completed.
        used: usize,
        /// Invocations needed by the next batch.
        needed: usize,
        /// Configured upper bound.
        limit: usize,
    },
    /// The logical bulk-storage charge would exceed the workspace budget.
    Workspace {
        /// Estimated peak bytes for the next operation.
        required: usize,
        /// Configured byte limit.
        limit: usize,
    },
    /// Numerical error invalidated the determinant-growth bound for row exchanges.
    UnstableExchange,
    /// Cooperative cancellation was requested.
    Cancelled,
}

impl From<TrainError> for CrossError {
    fn from(value: TrainError) -> Self {
        Self::Train(value)
    }
}

impl From<Cancelled> for CrossError {
    fn from(_: Cancelled) -> Self {
        Self::Cancelled
    }
}

impl std::fmt::Display for CrossError {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        match self {
            | Self::Train(err) => std::fmt::Display::fmt(err, f),
            | Self::InvalidAnchor(i) => write!(f, "invalid TT-cross anchor at position {i}"),
            | Self::NonFinite(index) => write!(f, "non-finite TT-cross sample at {index:?}"),
            | Self::Budget { used, needed, limit } => {
                write!(
                    f,
                    "TT-cross used {used} calls and needs another {needed} with limit {limit}"
                )
            },
            | Self::Workspace { required, limit } => {
                write!(
                    f,
                    "TT-cross workspace charge of {required} bytes exceeds {limit}"
                )
            },
            | Self::UnstableExchange => {
                f.write_str("TT-cross row exchanges exceeded the volume bound")
            },
            | Self::Cancelled => f.write_str("TT-cross cancelled"),
        }
    }
}

impl std::error::Error for CrossError {}

struct Oracle<'a, F> {
    shape: &'a [usize],
    options: &'a CrossOptions,
    f: &'a F,
    calls: usize,
    workspace: workspace::Workspace,
}

impl<F> Oracle<'_, F> {
    fn charge(
        &mut self,
        count: usize,
    ) -> Result<(), CrossError> {
        checkpoint()?;
        let limit = self.options.max_evaluations;
        if count > limit - self.calls {
            return Err(CrossError::Budget {
                used: self.calls,
                needed: count,
                limit,
            });
        }
        self.calls += count;
        Ok(())
    }
}

struct Witness {
    point: Vec<usize>,
    truth: f64,
    excess: f64,
}

struct Validation {
    exhaustive: bool,
    checked: usize,
    replayed: usize,
    panel_checks: usize,
    anchor_checks: usize,
    violations: usize,
    max_abs_error: f64,
    worst_index: Vec<usize>,
    witnesses: Vec<Witness>,
}

impl Validation {
    fn record(
        &mut self,
        options: &CrossOptions,
        fixed: &[&[usize]],
        point: &[usize],
        truth: f64,
        estimate: f64,
    ) -> Result<(), CrossError> {
        let error = (truth - estimate).abs();
        if !error.is_finite() {
            return Err(TrainError::Overflow.into());
        }
        if error > self.max_abs_error || self.worst_index.is_empty() {
            self.max_abs_error = error;
            self.worst_index = point.to_vec();
        }
        let excess =
            error - (options.absolute_tolerance + options.relative_tolerance * truth.abs());
        if excess > 0.0 {
            self.violations += 1;
            // A permanent path is already present in all future panels. It
            // must not evict another failure from the adaptive witness set.
            if fixed.binary_search(&point).is_ok() {
                return Ok(());
            }
            // Keep distinct violations in descending order of excess, breaking
            // ties by observation order. This also handles repeated draws.
            let pos = self.witnesses.partition_point(|w| w.excess >= excess);
            if pos < options.max_rank && !self.witnesses.iter().any(|w| w.point == point) {
                self.witnesses.insert(
                    pos,
                    Witness {
                        point: point.to_vec(),
                        truth,
                        excess,
                    },
                );
                self.witnesses.truncate(options.max_rank);
            }
        }
        Ok(())
    }
}

fn draw(
    shape: &[usize],
    rng: &mut Rng,
) -> Vec<usize> {
    shape
        .iter()
        .map(|&n| rng.below(n as u64) as usize)
        .collect()
}

fn decode(
    shape: &[usize],
    mut flat: usize,
) -> Vec<usize> {
    let mut point = vec![0; shape.len()];
    for (i, &n) in shape.iter().enumerate().rev() {
        point[i] = flat % n;
        flat /= n;
    }
    point
}

impl<F: Fn(&[usize]) -> f64 + Sync> Oracle<'_, F> {
    fn validate(
        &mut self,
        train: &TensorTrain,
        previous: &[Witness],
        fixed: &[&[usize]],
        challenge: Option<&[usize]>,
        rng: &mut Rng,
    ) -> Result<Validation, CrossError> {
        let limit = self.options.validation_samples;
        let full = size(self.shape).ok().filter(|&n| n <= limit);
        let copied = self.shape.len() == 1;
        let checked = if copied {
            self.shape[0]
        } else {
            full.unwrap_or(limit)
        };
        let mut result = Validation {
            exhaustive: copied || full.is_some(),
            checked,
            replayed: 0,
            panel_checks: 0,
            anchor_checks: 0,
            violations: 0,
            max_abs_error: 0.0,
            worst_index: Vec::new(),
            witnesses: Vec::new(),
        };
        if copied {
            result.worst_index.push(0);
            return Ok(result);
        }
        if !result.exhaustive {
            self.charge(fixed.len())?;
            for &point in fixed {
                checkpoint()?;
                let truth = (self.f)(point);
                if !truth.is_finite() {
                    return Err(CrossError::NonFinite(point.to_vec()));
                }
                result.record(self.options, fixed, point, truth, train.entry(point)?)?;
                result.anchor_checks += 1;
            }
            if let Some(point) = challenge {
                self.charge(1)?;
                let truth = (self.f)(point);
                if !truth.is_finite() {
                    return Err(CrossError::NonFinite(point.to_vec()));
                }
                result.record(self.options, fixed, point, truth, train.entry(point)?)?;
                result.panel_checks = 1;
            }
            for w in previous {
                result.record(
                    self.options,
                    fixed,
                    &w.point,
                    w.truth,
                    train.entry(&w.point)?,
                )?;
                result.replayed += 1;
            }
        }
        self.charge(checked)?;
        // Generate the same points irrespective of the number of workers.
        let batch = workspace::batch_size(self.shape.len());
        for start in (0..checked).step_by(batch) {
            checkpoint()?;
            let points: Vec<_> = (start..start.saturating_add(batch).min(checked))
                .map(|i| {
                    if result.exhaustive {
                        decode(self.shape, i)
                    } else {
                        draw(self.shape, rng)
                    }
                })
                .collect();
            let f = self.f;
            let pairs = par::try_map_indexed(points.len(), 16, |i| {
                checkpoint()?;
                let truth = f(&points[i]);
                if !truth.is_finite() {
                    return Err(CrossError::NonFinite(points[i].clone()));
                }
                Ok((truth, train.entry(&points[i])?))
            })?;
            for (point, (truth, estimate)) in points.iter().zip(pairs) {
                result.record(self.options, fixed, point, truth, estimate)?;
            }
        }
        Ok(result)
    }
}

/// Build a tensor train without allocating the dense grid.
///
/// All dimensions,
/// ranks and sample counts must be positive. Tolerances are nonnegative finite
/// numbers. The callback takes zero-based grid coordinates and must return the
/// same finite value on repeated calls. Calls may run concurrently.
///
/// A backward sweep builds suffix skeletons. A forward sweep on those suffixes
/// produces interpolating cores by complete residual pivoting and interleaved
/// volume-improving exchanges. Fresh anchors and prior failed checks enrich both
/// sweeps. The train is orthogonalized **before** its agreement is checked.
///
/// [`CrossStop::Sampled`] only describes observations. A sparse feature can be
/// missed entirely. [`CrossStop::SweepLimit`] returns the last train for
/// inspection even though it failed the requested tolerance. Use
/// [`tt_cross_with_anchors`] to specify known critical grid points.
///
/// # Errors
/// Returns [`CrossError`] for invalid input, non-finite samples, numerical or
/// allocation failure, exhaustion of a workspace or evaluation budget, or cancellation.
pub fn tt_cross<F>(
    shape: &[usize],
    options: &CrossOptions,
    f: F,
) -> Result<CrossReport, CrossError>
where
    F: Fn(&[usize]) -> f64 + Sync,
{
    tt_cross_with_anchors(shape, options, &[], f)
}

/// Run [`tt_cross`] with permanent grid points supplied by the caller.
///
/// Include representative points of rare configurations or disconnected
/// supports. Every prefix and suffix of each supplied point augments the
/// corresponding panel. A successful result also checks every distinct anchor,
/// independently of the random sample count. Anchor probes do not count as
/// independent samples for [`CrossReport::violation_fraction_bound`].
///
/// # Errors
/// As for [`tt_cross`]. Returns [`CrossError::InvalidAnchor`] for a malformed
/// point before evaluating the callback.
pub fn tt_cross_with_anchors<F>(
    shape: &[usize],
    options: &CrossOptions,
    anchors: &[&[usize]],
    f: F,
) -> Result<CrossReport, CrossError>
where
    F: Fn(&[usize]) -> f64 + Sync,
{
    if shape.is_empty()
        || shape.contains(&0)
        || options.max_rank == 0
        || options.max_sweeps == 0
        || options.enrichment == 0
        || options.validation_samples == 0
        || !options.absolute_tolerance.is_finite()
        || !options.relative_tolerance.is_finite()
        || options.absolute_tolerance < 0.0
        || options.relative_tolerance < 0.0
    {
        return Err(TrainError::InvalidInput.into());
    }
    if let Some(i) = anchors.iter().position(|point| {
        point.len() != shape.len() || point.iter().zip(shape).any(|(i, n)| i >= n)
    }) {
        return Err(CrossError::InvalidAnchor(i));
    }
    let workspace = workspace::Workspace::new(shape, options, anchors.len())?;
    let mut fixed = anchors.to_vec();
    fixed.sort_unstable();
    fixed.dedup();
    let mut oracle = Oracle {
        shape,
        options,
        f: &f,
        calls: 0,
        workspace,
    };
    let mut search_rng = Rng::new(options.seed);
    let mut validation_rng = search_rng.clone();
    validation_rng.jump();
    let mut left = Vec::new();
    let mut witnesses: Vec<Witness> = Vec::new();
    let mut tolerance = (options.relative_tolerance / shape.len() as f64).min(0.5);
    for sweeps in 1..=options.max_sweeps {
        checkpoint()?;
        let mut paths = Vec::new();
        if shape.len() > 1 {
            let path_count = options
                .enrichment
                .checked_add(fixed.len())
                .and_then(|n| n.checked_add(witnesses.len()))
                .ok_or(TrainError::Overflow)?;
            paths
                .try_reserve_exact(path_count)
                .map_err(|_| TrainError::Overflow)?;
            for i in 0..options.enrichment {
                paths.push(match (sweeps, i) {
                    | (1, 0) => vec![0; shape.len()],
                    | (1, 1) => shape.iter().map(|n| n - 1).collect(),
                    | _ => draw(shape, &mut search_rng),
                });
            }
            paths.extend(fixed.iter().map(|&point| point.to_vec()));
            paths.extend(witnesses.iter().map(|w| w.point.clone()));
        }
        let backward = oracle.sweep::<false>(&left, &paths, tolerance)?;
        let forward = oracle.sweep::<true>(&backward.links, &paths, tolerance)?;
        let train = TensorTrain::from_cores(forward.cores)?;
        let validation = oracle.validate(
            &train,
            &witnesses,
            &fixed,
            forward.witness.as_deref(),
            &mut validation_rng,
        )?;
        checkpoint()?;
        if validation.violations == 0 || sweeps == options.max_sweeps {
            let stop = if validation.violations > 0 {
                CrossStop::SweepLimit
            } else if validation.exhaustive {
                CrossStop::Exhaustive
            } else {
                CrossStop::Sampled
            };
            return Ok(CrossReport {
                train,
                stop,
                sweeps,
                evaluations: oracle.calls,
                checked: validation.checked,
                replayed: validation.replayed,
                panel_checks: validation.panel_checks,
                anchor_checks: validation.anchor_checks,
                violations: validation.violations,
                max_abs_error: validation.max_abs_error,
                worst_index: validation.worst_index,
                capped_bonds: forward.capped,
                max_panel_defect: forward.defect,
                forward_error_estimate: forward.envelope,
                exchanges: forward
                    .exchanges
                    .checked_add(backward.exchanges)
                    .ok_or(TrainError::Overflow)?,
                sweep_limit: options.max_sweeps,
            });
        }
        // Tighten the local pivot criterion even if the global failure
        // occurred at an entry near zero. The pointwise check never relaxes.
        tolerance *= 0.1;
        left = forward.links;
        let mut next = validation.witnesses;
        // Corrected witnesses still defend against later regressions. Only
        // evict them when active failures require their slots.
        for old in witnesses {
            if next.len() == options.max_rank {
                break;
            }
            if !next.iter().any(|w| w.point == old.point) {
                next.push(old);
            }
        }
        witnesses = next;
    }
    Err(TrainError::InvalidInput.into())
}
