//! Dimension-adaptive sparse quadrature with independent interpolation probes.
//!
//! On a downward-closed set I of multi-indices the three channels are
//!
//! `A(I) = sum_(i in I) tensor_j (U_(i_j) - U_(i_j-1))`.
//!
//! In channel zero U is the normalized Clenshaw–Curtis integral. In channels
//! one and two U interpolates at two off-grid points. All channels use the
//! same samples and their tensor differences annihilate constants. A mixed
//! interaction can vanish on the entire current sparse grid while remaining
//! visible at a probe. Its residual then forces exploration of deeper layers.

use std::cmp::Reverse;
use std::collections::BTreeMap;
use std::collections::BinaryHeap;
use std::collections::HashMap;
use std::collections::HashSet;
use std::f64::consts::PI;

use super::Integral;
use super::hp::normalized;
use super::rule_interval;
use crate::kernels::approx::chebyshev_points;
use crate::kernels::dd::Dd;
use crate::kernels::exact_eq;
use crate::kernels::par::try_map_indexed;

const CHANNELS: usize = 3;
const BATCH_WIDTH: usize = 16;
type Channels = [f64; CHANNELS];
// Positive levels only, ordered by dimension. Level zero is the midpoint.
type Index = Vec<(usize, usize)>;

/// Reason a valid sparse-grid estimate was returned.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SmolyakStop {
    /// Boundary, probe and roundoff indicators are all within tolerance.
    Converged,
    /// The next complete admissible expansion would exceed the sample budget.
    EvaluationLimit,
    /// An axis would have indistinguishable nodes or probes in floating point.
    Resolution,
    /// The remaining indicators are at the estimated roundoff floor.
    Roundoff,
}

/// Sparse-grid integral, work and adaptation diagnostics.
#[derive(Clone, Debug, PartialEq)]
pub struct SmolyakReport {
    /// Signed estimate, absolute error indicator, sample count and convergence flag.
    pub integral: Integral,
    /// Termination reason.
    pub stop: SmolyakStop,
    /// Number of tensor differences in the final downward-closed set.
    pub indices: usize,
    /// Highest level used on each axis. Level zero uses only the midpoint.
    pub levels: Vec<usize>,
    /// Sum of the maximal-index indicators, in integral units.
    pub boundary_error: f64,
    /// Maximum absolute interpolation residual times box volume.
    pub probe_error: f64,
    /// Number of adaptive expansions, excluding the initial grid.
    pub batches: usize,
}

/// Failure to obtain a valid sparse quadrature estimate.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SmolyakError {
    /// The bounds have different or zero lengths or contain nonfinite entries.
    InvalidBox,
    /// Both tolerances are zero or a tolerance is negative or nonfinite.
    InvalidTolerance,
    /// The budget cannot cover the full level-two grid and both probes.
    InitialBudget,
    /// A necessary initial node or probe is indistinguishable from another.
    InitialResolution,
    /// An integrand evaluation returned a nonfinite value.
    NonFiniteSample,
    /// A transform, indicator or final integral is nonfinite.
    NonFiniteEstimate,
    /// The tensor work cannot be indexed by the host.
    SizeOverflow,
    /// A sparse-grid index lost its predecessor or was admitted twice.
    InvalidFrontier,
    /// Cooperative cancellation was requested.
    Cancelled,
}

impl std::fmt::Display for SmolyakError {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        f.write_str(match self {
            | Self::InvalidBox => {
                "Smolyak bounds must be finite and have the same positive dimension"
            },
            | Self::InvalidTolerance => {
                "Smolyak tolerances must be finite, nonnegative and not both zero"
            },
            | Self::InitialBudget => {
                "insufficient samples for the complete Smolyak level-two grid and probes"
            },
            | Self::InitialResolution => {
                "initial Smolyak grid has indistinguishable nodes or probes"
            },
            | Self::NonFiniteSample => "nonfinite Smolyak sample",
            | Self::NonFiniteEstimate => "nonfinite Smolyak estimate",
            | Self::SizeOverflow => "Smolyak tensor index exceeds addressable size",
            | Self::InvalidFrontier => "Smolyak grid lost its downward-closure invariant",
            | Self::Cancelled => "Smolyak cubature cancelled",
        })
    }
}

impl std::error::Error for SmolyakError {}

/// Integrates a finite function on a closed box using dimension-adaptive
/// Smolyak differences.
///
/// Reversing an axis negates the result. A degenerate
/// box needs no samples. Otherwise, at least `2*d*d + 2*d + 3` evaluations
/// are needed for the complete total-level-two grid and two off-grid probes.
/// Each distinct tensor node is sampled only at its first level.
///
/// The estimator compares the sum of maximal mixed surpluses, off-grid
/// interpolation residuals and roundoff with `max(abs_tol, rel_tol * |value|)`.
/// This is a heuristic for smooth functions with sparse mixed dependence.
/// Features missed by both probes and all grid nodes can evade detection.
/// A valid report can be unconverged. Inspect [`SmolyakReport::stop`].
///
/// # Errors
/// Returns [`SmolyakError`] for invalid bounds or tolerances, insufficient
/// initial resolution or budget, nonfinite results, size overflow, inconsistent
/// predecessor data or cancellation.
pub fn cubature_smolyak(
    mut f: impl FnMut(&[f64]) -> f64,
    lo: &[f64],
    hi: &[f64],
    abs_tol: f64,
    rel_tol: f64,
    max_evaluations: usize,
) -> Result<SmolyakReport, SmolyakError> {
    solve(
        |work| {
            let mut point = work.midpoints();
            (0..work.len())
                .map(|i| work.sample(i, &mut point, &mut f))
                .collect()
        },
        lo,
        hi,
        abs_tol,
        rel_tol,
        max_evaluations,
        false,
    )
}

/// [`cubature_smolyak`] with parallel sampling and independent parallel tensor
/// reductions.
///
/// For a pure callback, the ordered commit and the reports are
/// bit-identical to the sequential method irrespective of worker count.
///
/// # Errors
/// Same conditions as [`cubature_smolyak`].
pub fn cubature_smolyak_par(
    f: impl Fn(&[f64]) -> f64 + Sync,
    lo: &[f64],
    hi: &[f64],
    abs_tol: f64,
    rel_tol: f64,
    max_evaluations: usize,
) -> Result<SmolyakReport, SmolyakError> {
    solve(
        |work| {
            // Fixed blocks amortize full-coordinate scratch and flatten
            // without a second allocation or any floating-point reduction.
            const BLOCK: usize = 16;
            let blocks = try_map_indexed(work.len().div_ceil(BLOCK), 2, |block| {
                let mut point = work.midpoints();
                let mut values = [0.0; BLOCK];
                let start = block * BLOCK;
                for (offset, out) in values.iter_mut().take(work.len() - start).enumerate() {
                    *out = work.sample(start + offset, &mut point, &f)?;
                }
                Ok::<_, SmolyakError>(values)
            })?;
            let mut values = blocks.into_flattened();
            values.truncate(work.len());
            Ok(values)
        },
        lo,
        hi,
        abs_tol,
        rel_tol,
        max_evaluations,
        true,
    )
}

// Keep the box Jacobian as a binary scale. Multiplying widths in input
// order can overflow before later small widths or ordinates are applied.
#[derive(Clone, Copy)]
struct Scale {
    mantissa: f64,
    exponent: i64,
}

impl Scale {
    fn multiply(
        &mut self,
        mut x: f64,
    ) {
        if x < f64::MIN_POSITIVE {
            x *= 18_014_398_509_481_984.0;
            self.exponent -= 54;
        }
        let bits = x.to_bits();
        self.exponent += (bits >> 52) as i64 - 1023;
        self.mantissa *= f64::from_bits((bits & ((1_u64 << 52) - 1)) | (1023_u64 << 52));
        if self.mantissa >= 2.0 {
            self.mantissa *= 0.5;
            self.exponent += 1;
        }
    }

    fn apply(
        mut self,
        x: f64,
    ) -> Result<f64, SmolyakError> {
        if !x.is_finite() {
            return Err(SmolyakError::NonFiniteEstimate);
        }
        if x == 0.0 {
            return Ok(x);
        }
        self.multiply(x.abs());
        let y = match self.exponent {
            | 1024.. => return Err(SmolyakError::NonFiniteEstimate),
            | ..=-1076 => 0.0,
            | -1075..=-1023 => {
                self.mantissa * 2.0_f64.powi((self.exponent + 54) as i32) / 18_014_398_509_481_984.0
            },
            | _ => self.mantissa * 2.0_f64.powi(self.exponent as i32),
        };
        Ok(y.copysign(x))
    }
}

struct AxisNode {
    // Minimal level and local ordinal that own the sample.
    birth: usize,
    ordinal: usize,
    raw: Channels,
    delta: Channels,
}

struct Rule {
    nodes: Vec<AxisNode>,
    fresh: Vec<f64>,
}

struct Axis {
    lo: f64,
    hi: f64,
    mid: f64,
    probes: [f64; 2],
    rules: Vec<Rule>,
}

impl Axis {
    fn new(
        lo: f64,
        hi: f64,
        axis: usize,
    ) -> Result<Self, SmolyakError> {
        let (mid, half) = rule_interval(lo, hi);
        // Avoid testing only the main diagonal and its reflection. Keep
        // |t| above 1/sqrt(3), so products of squared coordinates are
        // visible at least at the scale of their normalized integral.
        let t = match axis % 4 {
            | 0 => [2.0 / 3.0, -0.6],
            | 1 => [-0.6, 0.8],
            | 2 => [0.8, 2.0 / 3.0],
            | _ => [-5.0 / 7.0, -0.8],
        };
        let probes = t.map(|u| {
            let width = hi - lo;
            if width.is_subnormal() || width < mid.abs() {
                f64::midpoint(1.0, u).mul_add(width, lo)
            } else {
                mid + half * u
            }
        });
        if !(lo < mid && mid < hi)
            || exact_eq(probes[0], probes[1])
            || probes
                .iter()
                .any(|&x| !(lo < x && x < hi) || exact_eq(x, mid))
        {
            return Err(SmolyakError::InitialResolution);
        }
        let zero = Rule {
            nodes: vec![AxisNode {
                birth: 0,
                ordinal: 0,
                raw: [1.0; CHANNELS],
                delta: [1.0; CHANNELS],
            }],
            fresh: vec![mid],
        };
        Ok(Self {
            lo,
            hi,
            mid,
            probes,
            rules: vec![zero],
        })
    }

    fn ensure(
        &mut self,
        level: usize,
    ) -> Result<(), SmolyakError> {
        while self.rules.len() <= level {
            let l = self.rules.len();
            let n = 1_usize
                .checked_shl(l as u32)
                .ok_or(SmolyakError::SizeOverflow)?;
            if (PI / n as f64).cos() >= 1.0 {
                return Err(SmolyakError::InitialResolution);
            }
            let xs = chebyshev_points(n, self.lo, self.hi);
            if xs.windows(2).any(|p| p[0] <= p[1])
                || self
                    .probes
                    .iter()
                    .any(|&p| xs.iter().any(|&x| exact_eq(x, p)))
            {
                return Err(SmolyakError::InitialResolution);
            }
            let rule = crate::kernels::reuse::global_pool().clenshaw_curtis_rule(n);
            let interpolation = self
                .probes
                .map(|x| cardinal(&rule.0, normalized(x, self.lo, self.hi)));
            let previous = &self.rules[l - 1];
            let mut fresh = Vec::new();
            let mut nodes = Vec::with_capacity(n + 1);
            for (k, x) in xs.into_iter().enumerate() {
                let raw = [0.5 * rule.1[k], interpolation[0][k], interpolation[1][k]];
                let old = if l == 1 {
                    (k == 1).then_some(0)
                } else {
                    k.is_multiple_of(2).then_some(k / 2)
                };
                if let Some(j) = old {
                    let parent = &previous.nodes[j];
                    let delta = std::array::from_fn(|i| raw[i] - parent.raw[i]);
                    nodes.push(AxisNode {
                        birth: parent.birth,
                        ordinal: parent.ordinal,
                        raw,
                        delta,
                    });
                } else {
                    nodes.push(AxisNode {
                        birth: l,
                        ordinal: fresh.len(),
                        raw,
                        delta: raw,
                    });
                    fresh.push(x);
                }
            }
            self.rules.push(Rule { nodes, fresh });
        }
        Ok(())
    }
}

// Second barycentric formula, with the half weights of the Lobatto endpoints.
fn cardinal(
    nodes: &[f64],
    t: f64,
) -> Vec<f64> {
    let n = nodes.len() - 1;
    let mut weights = Vec::with_capacity(n + 1);
    let mut sum = Dd::ZERO;
    for (k, &x) in nodes.iter().enumerate() {
        if exact_eq(x, t) {
            let mut unit = vec![0.0; n + 1];
            unit[k] = 1.0;
            return unit;
        }
        let sign = if k.is_multiple_of(2) {
            1.0
        } else {
            -1.0
        };
        let magnitude = if k == 0 || k == n { 0.5 } else { 1.0 };
        let v = sign * magnitude / (t - x);
        weights.push(v);
        sum += Dd::from_f64(v);
    }
    for w in &mut weights {
        *w /= sum.to_f64();
    }
    weights
}

fn fresh_count(index: &Index) -> Option<usize> {
    index.iter().try_fold(1_usize, |count, &(_, l)| {
        let power = if l == 1 { 1 } else { l - 1 };
        count.checked_shl(power as u32).filter(|&n| n != 0)
    })
}

struct Work<'a> {
    axes: &'a [Axis],
    indices: &'a [Index],
    starts: Vec<usize>,
    samples: usize,
    initial: bool,
}

impl Work<'_> {
    const fn len(&self) -> usize {
        self.samples + if self.initial { 2 } else { 0 }
    }

    fn midpoints(&self) -> Vec<f64> {
        self.axes.iter().map(|axis| axis.mid).collect()
    }

    fn sample(
        &self,
        i: usize,
        point: &mut [f64],
        mut f: impl FnMut(&[f64]) -> f64,
    ) -> Result<f64, SmolyakError> {
        if crate::cancellation::is_cancelled() {
            return Err(SmolyakError::Cancelled);
        }
        let y = if i >= self.samples {
            // Probes are the final two requests, after all tensor nodes.
            for (coordinate, axis) in point.iter_mut().zip(self.axes) {
                *coordinate = axis.probes[i - self.samples];
            }
            f(point)
        } else {
            let term = self.starts.partition_point(|&start| start <= i) - 1;
            let mut offset = i - self.starts[term];
            for &(axis, l) in self.indices[term].iter().rev() {
                let fresh = &self.axes[axis].rules[l].fresh;
                point[axis] = fresh[offset % fresh.len()];
                offset /= fresh.len();
            }
            let value = f(point);
            // Restore only the non-midpoint axes. For the initial grid
            // this costs at most two stores, independent of dimension.
            for &(axis, _) in &self.indices[term] {
                point[axis] = self.axes[axis].mid;
            }
            value
        };
        if y.is_finite() {
            Ok(y)
        } else {
            Err(SmolyakError::NonFiniteSample)
        }
    }
}

type Evaluations = Result<Vec<f64>, SmolyakError>;

struct Contribution {
    channels: [Dd; CHANNELS],
    magnitude: Dd,
}

struct Sparse {
    axes: Vec<Axis>,
    // Each block holds only points born at precisely its multi-index.
    samples: HashMap<Index, Vec<f64>>,
    accepted: HashSet<Index>,
    // Nonnegative finite priorities are ordered by their IEEE bits.
    // Equal priorities prefer lower total level, then lexicographic order.
    active: BinaryHeap<(u64, Reverse<usize>, Reverse<Index>)>,
    boundary: BTreeMap<Index, f64>,
    sum: [Dd; CHANNELS],
    magnitude: Dd,
    probes: [f64; 2],
    scale: f64,
    evaluations: usize,
    levels: Vec<usize>,
}

fn predecessors(index: &Index) -> impl Iterator<Item = Index> {
    (0..index.len()).map(move |i| {
        let mut lower = index.clone();
        if lower[i].1 == 1 {
            lower.remove(i);
        } else {
            lower[i].1 -= 1;
        }
        lower
    })
}

fn successor(
    index: &Index,
    axis: usize,
) -> Index {
    let mut next = index.clone();
    match index.binary_search_by_key(&axis, |&(d, _)| d) {
        | Ok(i) => next[i].1 += 1,
        | Err(i) => next.insert(i, (axis, 1)),
    }
    next
}

impl Sparse {
    // Every tensor node has a unique minimal-level tuple. The lower-set
    // invariant guarantees that its block is present. No floating-point
    // coordinate keys, near-equality tests or resampling are required.
    fn score(
        &self,
        index: &Index,
    ) -> Result<Contribution, SmolyakError> {
        let terms = index.iter().try_fold(1_usize, |n, &(j, l)| {
            n.checked_mul(self.axes[j].rules[l].nodes.len())
                .ok_or(SmolyakError::SizeOverflow)
        })?;
        let mut channels = [Dd::ZERO; CHANNELS];
        let mut magnitude = Dd::ZERO;
        let mut key = Vec::with_capacity(index.len());
        let center = self
            .samples
            .get(&key)
            .and_then(|v| v.first())
            .ok_or(SmolyakError::InvalidFrontier)?
            / self.scale;
        for i in 0..terms {
            if i.is_multiple_of(1024) && crate::cancellation::is_cancelled() {
                return Err(SmolyakError::Cancelled);
            }
            key.clear();
            let mut stride = terms;
            let mut slot = 0;
            let mut weights = [1.0; CHANNELS];
            for &(j, l) in index {
                let rules = &self.axes[j].rules;
                let nodes = &rules[l].nodes;
                stride /= nodes.len();
                let node = &nodes[i / stride % nodes.len()];
                if node.birth > 0 {
                    key.push((j, node.birth));
                    slot = slot * rules[node.birth].fresh.len() + node.ordinal;
                }
                for (w, delta) in weights.iter_mut().zip(node.delta) {
                    *w *= delta;
                }
            }
            let sample = self
                .samples
                .get(&key)
                .and_then(|v| v.get(slot))
                .ok_or(SmolyakError::InvalidFrontier)?
                / self.scale;
            // Each nonempty tensor difference vanishes on constants.
            let value = if index.is_empty() {
                sample
            } else {
                sample - center
            };
            let mut largest = 0.0_f64;
            for (sum, w) in channels.iter_mut().zip(weights) {
                let term = Dd::from_f64(value) * Dd::from_f64(w);
                *sum += term;
                largest = largest.max(term.to_f64().abs());
            }
            magnitude += Dd::from_f64(largest);
        }
        if !magnitude.is_finite() || channels.iter().any(|x| !x.is_finite()) {
            return Err(SmolyakError::NonFiniteEstimate);
        }
        Ok(Contribution { channels, magnitude })
    }

    fn rescale(
        &mut self,
        values: &[f64],
    ) {
        let scale = values.iter().map(|x| x.abs()).fold(self.scale, f64::max);
        if scale > self.scale {
            let ratio = self.scale / scale;
            for v in &mut self.sum {
                *v *= Dd::from_f64(ratio);
            }
            self.magnitude *= Dd::from_f64(ratio);
            for v in self.boundary.values_mut() {
                *v *= ratio;
            }
            let mut candidates = std::mem::take(&mut self.active).into_vec();
            for (priority, _, _) in &mut candidates {
                *priority = (f64::from_bits(*priority) * ratio).to_bits();
            }
            self.active = BinaryHeap::from(candidates);
            self.scale = scale;
        } else if self.scale == 0.0 {
            self.scale = 1.0;
        }
    }

    fn evaluate(
        &mut self,
        indices: Vec<Index>,
        evaluate: &mut impl FnMut(&Work<'_>) -> Evaluations,
        parallel: bool,
    ) -> Result<(), SmolyakError> {
        let initial = self.samples.is_empty();
        let mut starts = Vec::with_capacity(indices.len());
        let mut samples = 0_usize;
        for index in &indices {
            for &(j, l) in index {
                self.axes[j].ensure(l)?;
            }
            starts.push(samples);
            samples = samples
                .checked_add(fresh_count(index).ok_or(SmolyakError::SizeOverflow)?)
                .ok_or(SmolyakError::SizeOverflow)?;
        }
        let work = Work {
            axes: &self.axes,
            indices: &indices,
            starts,
            samples,
            initial,
        };
        let values = evaluate(&work)?;
        let starts = work.starts;
        self.rescale(&values);
        if initial {
            self.probes = [values[samples], values[samples + 1]];
        }
        self.evaluations += values.len();
        for (i, index) in indices.iter().enumerate() {
            let end = starts.get(i + 1).copied().unwrap_or(samples);
            if self
                .samples
                .insert(index.clone(), values[starts[i]..end].to_vec())
                .is_some()
            {
                return Err(SmolyakError::InvalidFrontier);
            }
        }

        let scores = if parallel {
            try_map_indexed(indices.len(), 2, |i| self.score(&indices[i]))?
        } else {
            indices
                .iter()
                .map(|i| self.score(i))
                .collect::<Result<Vec<_>, _>>()?
        };
        // Commit tensor differences in plan order, never in hash or worker order.
        for (index, score) in indices.into_iter().zip(scores) {
            for &(j, l) in &index {
                self.levels[j] = self.levels[j].max(l);
            }
            self.magnitude += score.magnitude;
            let mut indicator = 0.0_f64;
            for (total, contribution) in self.sum.iter_mut().zip(score.channels) {
                *total += contribution;
                indicator = indicator.max(contribution.to_f64().abs());
            }
            let level = index.iter().map(|&(_, l)| l).sum::<usize>();
            if initial && level < 2 {
                self.accepted.insert(index);
                continue;
            }
            // Keep a maximal term in the error sum until a successor has
            // actually been computed, even when it has already been promoted.
            for parent in predecessors(&index) {
                self.boundary.remove(&parent);
            }
            self.boundary.insert(index.clone(), indicator);
            let priority = if indicator <= 16.0 * f64::EPSILON * score.magnitude.to_f64() {
                0.0
            } else {
                indicator / fresh_count(&index).ok_or(SmolyakError::SizeOverflow)? as f64
            };
            self.active
                .push((priority.to_bits(), Reverse(level), Reverse(index)));
        }
        Ok(())
    }

    fn expand(
        &mut self,
        remaining: usize,
    ) -> Result<Option<Vec<Index>>, SmolyakError> {
        let mut next = Vec::new();
        let mut budget = remaining;
        // A promotion need not unlock any children until another backward
        // neighbour is accepted. Keep promoting until at least one new
        // tensor is admitted. Every finite lower set has a pure-axis child.
        while next.is_empty() {
            let &(best, ..) = self.active.peek().ok_or(SmolyakError::InvalidFrontier)?;
            let threshold = (f64::from_bits(best) * 0.125).to_bits();
            for _ in 0..BATCH_WIDTH {
                if crate::cancellation::is_cancelled() {
                    return Err(SmolyakError::Cancelled);
                }
                let Some((priority, level, Reverse(index))) = self.active.pop() else {
                    break;
                };
                if priority < threshold {
                    self.active.push((priority, level, Reverse(index)));
                    break;
                }
                self.accepted.insert(index.clone());
                let mut children = Vec::new();
                for j in 0..self.axes.len() {
                    let child = successor(&index, j);
                    if !predecessors(&child).all(|p| self.accepted.contains(&p)) {
                        continue;
                    }
                    // Every child is emitted exactly when its last predecessor
                    // joins the accepted set. Reserve this promotion atomically.
                    let Some(rest) = fresh_count(&child).and_then(|n| budget.checked_sub(n)) else {
                        self.accepted.remove(&index);
                        self.active.push((priority, level, Reverse(index)));
                        return Ok((!next.is_empty()).then_some(next));
                    };
                    budget = rest;
                    children.push(child);
                }
                next.extend(children);
            }
        }
        Ok(Some(next))
    }
}

fn initial_indices(d: usize) -> Vec<Index> {
    let mut indices = vec![vec![]];
    indices.extend((0..d).map(|j| vec![(j, 1)]));
    for j in 0..d {
        indices.push(vec![(j, 2)]);
        for k in j + 1..d {
            indices.push(vec![(j, 1), (k, 1)]);
        }
    }
    indices
}

fn solve(
    mut evaluate: impl FnMut(&Work<'_>) -> Evaluations,
    lo: &[f64],
    hi: &[f64],
    abs_tol: f64,
    rel_tol: f64,
    max_evaluations: usize,
    parallel: bool,
) -> Result<SmolyakReport, SmolyakError> {
    let d = lo.len();
    if d == 0 || hi.len() != d || lo.iter().chain(hi).any(|x| !x.is_finite()) {
        return Err(SmolyakError::InvalidBox);
    }
    if !(abs_tol.is_finite()
        && rel_tol.is_finite()
        && abs_tol >= 0.0
        && rel_tol >= 0.0
        && (abs_tol > 0.0 || rel_tol > 0.0))
    {
        return Err(SmolyakError::InvalidTolerance);
    }
    if crate::cancellation::is_cancelled() {
        return Err(SmolyakError::Cancelled);
    }
    if lo.iter().zip(hi).any(|(&a, &b)| exact_eq(a, b)) {
        return Ok(SmolyakReport {
            integral: Integral {
                value: 0.0,
                error: 0.0,
                evaluations: 0,
                converged: true,
            },
            stop: SmolyakStop::Converged,
            indices: 0,
            levels: vec![0; d],
            boundary_error: 0.0,
            probe_error: 0.0,
            batches: 0,
        });
    }
    if d.checked_mul(2 * d + 2)
        .and_then(|n| n.checked_add(3))
        .is_none_or(|n| n > max_evaluations)
    {
        return Err(SmolyakError::InitialBudget);
    }
    let mut volume = Scale {
        mantissa: 1.0,
        exponent: 0,
    };
    let mut sign = 1.0;
    let mut axes = Vec::with_capacity(d);
    for (j, (&a, &b)) in lo.iter().zip(hi).enumerate() {
        let (l, h) = (a.min(b), a.max(b));
        if a > b {
            sign = -sign;
        }
        if (h - l).is_finite() {
            volume.multiply(h - l);
        } else {
            volume.multiply(0.5 * h - 0.5 * l);
            volume.exponent += 1;
        }
        axes.push(Axis::new(l, h, j)?);
    }
    let mut grid = Sparse {
        axes,
        samples: HashMap::new(),
        accepted: HashSet::new(),
        active: BinaryHeap::new(),
        boundary: BTreeMap::new(),
        sum: [Dd::ZERO; CHANNELS],
        magnitude: Dd::ZERO,
        probes: [0.0; 2],
        scale: 0.0,
        evaluations: 0,
        levels: vec![0; d],
    };
    grid.evaluate(initial_indices(d), &mut evaluate, parallel)?;
    let mut batches = 0;
    loop {
        if crate::cancellation::is_cancelled() {
            return Err(SmolyakError::Cancelled);
        }
        if grid.sum.iter().any(|x| !x.is_finite()) || !grid.magnitude.is_finite() {
            return Err(SmolyakError::NonFiniteEstimate);
        }
        let mut scale = volume;
        scale.multiply(grid.scale);
        let value = sign * scale.apply(grid.sum[0].to_f64())?;
        let boundary = grid
            .boundary
            .values()
            .fold(Dd::ZERO, |s, &x| s + Dd::from_f64(x))
            .to_f64();
        let probes = grid
            .probes
            .iter()
            .zip(&grid.sum[1..])
            .map(|(&actual, &prediction)| {
                (Dd::from_f64(actual / grid.scale) - prediction)
                    .to_f64()
                    .abs()
            })
            .fold(0.0_f64, f64::max);
        let floor = 16.0 * f64::EPSILON * grid.magnitude.to_f64();
        let boundary_error = scale.apply(boundary)?;
        let probe_error = scale.apply(probes)?;
        let raw = boundary.max(probes).max(floor);
        let mut error = scale.apply(raw)?;
        if raw > 0.0 {
            error = error.max(f64::from_bits(1));
        }
        let stop = if error <= abs_tol.max(rel_tol * value.abs()) {
            SmolyakStop::Converged
        } else if boundary.max(probes) <= floor {
            SmolyakStop::Roundoff
        } else {
            match grid.expand(max_evaluations - grid.evaluations)? {
                | None => SmolyakStop::EvaluationLimit,
                | Some(next) => {
                    match grid.evaluate(next, &mut evaluate, parallel) {
                        | Ok(()) => {
                            batches += 1;
                            continue;
                        },
                        | Err(SmolyakError::InitialResolution) => SmolyakStop::Resolution,
                        | Err(error) => return Err(error),
                    }
                },
            }
        };
        return Ok(SmolyakReport {
            integral: Integral {
                value,
                error,
                evaluations: grid.evaluations,
                converged: stop == SmolyakStop::Converged,
            },
            stop,
            indices: grid.samples.len(),
            levels: grid.levels,
            boundary_error,
            probe_error,
            batches,
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complete_second_layer_visits_each_point_once() -> Result<(), SmolyakError> {
        const DIM: usize = 12;
        const COST: usize = 2 * DIM * DIM + 2 * DIM + 3;
        let mut seen = HashSet::new();
        let report = cubature_smolyak(
            |x| {
                let key: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
                assert!(seen.insert(key));
                x[3] * x[3] + x[7]
            },
            &[0.0; DIM],
            &[1.0; DIM],
            1e-10,
            0.0,
            COST,
        )?;
        assert_eq!(report.integral.evaluations, COST);
        assert_eq!(seen.len(), COST);
        assert_eq!(report.indices, 1 + 2 * DIM + DIM * (DIM - 1) / 2);
        assert_eq!(report.stop, SmolyakStop::Converged);
        assert!((report.integral.value - 5.0 / 6.0).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn probes_expose_an_interaction_invisible_on_all_axis_pairs() -> Result<(), SmolyakError> {
        let f = |x: &[f64]| x.iter().map(|&v| v * v).product::<f64>();
        let root = cubature_smolyak(f, &[-1.0; 3], &[1.0; 3], 1e-10, 0.0, 27)?;
        assert_eq!(root.stop, SmolyakStop::EvaluationLimit);
        assert!(exact_eq(root.integral.value, 0.0));
        assert!(exact_eq(root.boundary_error, 0.0));
        assert!(root.probe_error > 0.1);
        let mut seen = HashSet::new();
        let report = cubature_smolyak(
            |x| {
                let key: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
                assert!(seen.insert(key));
                f(x)
            },
            &[-1.0; 3],
            &[1.0; 3],
            1e-10,
            0.0,
            4096,
        )?;
        assert_eq!(seen.len(), report.integral.evaluations);
        assert!(report.batches > 0 && report.integral.converged);
        assert!((report.integral.value - 8.0 / 27.0).abs() < 1e-12);
        for workers in [1, 4] {
            let parallel = crate::execution::with_scoped_pool(Some(workers), || {
                cubature_smolyak_par(f, &[-1.0; 3], &[1.0; 3], 1e-10, 0.0, 4096)
            })?;
            assert_eq!(parallel, report);
        }
        Ok(())
    }

    #[test]
    fn anisotropic_growth_preserves_orientation() -> Result<(), SmolyakError> {
        let mut lo = [-1.0; 6];
        let mut hi = [1.0; 6];
        std::mem::swap(&mut lo[4], &mut hi[4]);
        let report = cubature_smolyak(|x| x[0].powi(8), &lo, &hi, 1e-10, 0.0, 512)?;
        assert!(report.integral.converged);
        assert!(report.levels[0] > 2);
        assert!(report.levels[1..].iter().all(|&l| l == 2));
        assert!((report.integral.value + 64.0 / 9.0).abs() < 1e-11);
        Ok(())
    }

    #[test]
    fn box_scale_survives_intermediate_overflow() -> Result<(), SmolyakError> {
        let hi = [800, 700, -850, -650].map(|e| 2.0_f64.powi(e));
        let report = cubature_smolyak(|_| 1.0, &[0.0; 4], &hi, 1e-10, 0.0, 43)?;
        assert_eq!(report.stop, SmolyakStop::Converged);
        assert!(exact_eq(report.integral.value, 1.0));
        let floor = cubature_smolyak(|_| 1.0, &[0.0], &[1.0], 1e-30, 0.0, 100)?;
        assert_eq!(floor.stop, SmolyakStop::Roundoff);
        Ok(())
    }

    #[test]
    fn failures_are_explicit_and_initial_budget_is_atomic() -> Result<(), SmolyakError> {
        fn unreachable(_: &[f64]) -> f64 {
            panic!("no samples expected")
        }
        assert_eq!(
            cubature_smolyak(unreachable, &[0.0], &[], 1.0, 0.0, 100),
            Err(SmolyakError::InvalidBox)
        );
        assert_eq!(
            cubature_smolyak(unreachable, &[0.0], &[f64::NAN], 1.0, 0.0, 100),
            Err(SmolyakError::InvalidBox)
        );
        assert_eq!(
            cubature_smolyak(unreachable, &[0.0], &[1.0], 0.0, 0.0, 100),
            Err(SmolyakError::InvalidTolerance)
        );
        assert_eq!(
            cubature_smolyak(unreachable, &[0.0; 3], &[1.0; 3], 1.0, 0.0, 26),
            Err(SmolyakError::InitialBudget)
        );
        assert_eq!(
            cubature_smolyak(unreachable, &[1.0], &[1.0_f64.next_up()], 1.0, 0.0, 100),
            Err(SmolyakError::InitialResolution)
        );
        let empty = cubature_smolyak(unreachable, &[1.0], &[1.0], 1.0, 0.0, 0)?;
        assert_eq!(empty.integral.evaluations, 0);
        assert_eq!(
            cubature_smolyak(|_| f64::INFINITY, &[0.0], &[1.0], 1.0, 0.0, 100),
            Err(SmolyakError::NonFiniteSample)
        );
        Ok(())
    }
}
