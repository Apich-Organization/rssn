//! Nested Clenshaw–Curtis integration with off-grid residual checks.
//!
//! With Chebyshev coefficients `c_j` on the fine Lobatto grid, aliasing at
//! the even nodes gives the exact polynomial identity
//!
//! `P_n - P_(n/2) = sum_(j>n/2) c_j (T_j - T_(n-j))`.
//!
//! This yields both the integral difference and the full interpolation
//! discrepancy from a *single* DCT-I. Folding a second time gives the previous
//! discrepancy for the degree-vs-bisection decision, even on a fresh panel.
//! Samples at ±1/3 check aliasing common to both grids. After bisection the
//! left probe is the right probe of the left child and vice versa.

use std::collections::BinaryHeap;

use super::Integral;
use super::partition::Estimate;
use super::partition::Panel;
use super::partition::Totals;
use super::rule_interval;
use crate::kernels::approx::ChebSeries;
use crate::kernels::approx::chebyshev_points;
use crate::kernels::approx::clenshaw;
use crate::kernels::exact_eq;
use crate::kernels::par::try_map_indexed;

const BASE: usize = 16;
const MAX_DEGREE: usize = 128;
const INITIAL_COST: usize = BASE + 3;
const SPLIT_COST: usize = 2 * BASE;
const BATCH_WIDTH: usize = 32;
const NOISE: f64 = 32.0 * f64::EPSILON;

/// Why a valid partition was returned by [`integrate_hp`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HpStop {
    /// The sum of the local indicators is within the requested tolerance.
    Converged,
    /// The next complete refinement would exceed the evaluation budget.
    EvaluationLimit,
    /// All remaining discrepancies are at the roundoff floor.
    Roundoff,
    /// A needed refinement would collapse distinct nodes in floating point.
    Resolution,
}

/// Estimate and work breakdown of [`integrate_hp`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HpReport {
    /// Signed integral, absolute error indicator, callback count and convergence flag.
    pub integral: Integral,
    /// Reason for termination, including the cause of non-convergence.
    pub stop: HpStop,
    /// Final number of subintervals, zero for equal bounds.
    pub panels: usize,
    /// Number of completed degree doublings across all subintervals.
    pub degree_doublings: usize,
    /// Largest interpolation degree used, zero for equal bounds.
    pub peak_degree: usize,
    /// Number of completed adaptive batches, excluding the initial partition.
    pub refinement_batches: usize,
    /// Most parent panels refined together in a single adaptive batch.
    pub peak_batch_panels: usize,
}

/// Failure to obtain a valid estimate from [`integrate_hp`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HpError {
    /// Either bound is nonfinite.
    InvalidInterval,
    /// Tolerances must be finite, nonnegative and not both zero.
    InvalidTolerance,
    /// Breakpoints must be strictly increasing and strictly inside the domain.
    InvalidBreakpoints,
    /// Each initial interval needs at least 19 evaluations.
    InitialBudget,
    /// Initial Lobatto nodes and probes are not all distinct in floating point.
    InitialResolution,
    /// The callback returned a nonfinite value.
    NonFiniteSample {
        /// Physical coordinate of the failing sample.
        x: f64,
        /// Which one-sided limit or interior value was requested.
        side: HpSide,
    },
    /// A panel or the pairwise reduction overflowed.
    NonFiniteEstimate,
    /// The host cancelled the computation.
    Cancelled,
}

impl std::fmt::Display for HpError {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        f.write_str(match self {
            | Self::InvalidInterval => "hp quadrature requires finite endpoints",
            | Self::InvalidTolerance => {
                "hp tolerances must be finite, nonnegative and not both zero"
            },
            | Self::InvalidBreakpoints => "hp breakpoints must be strictly increasing and interior",
            | Self::InitialBudget => {
                "hp quadrature requires at least 19 samples per initial interval"
            },
            | Self::InitialResolution => "initial hp grid has indistinguishable nodes",
            | Self::NonFiniteSample { x, side } => {
                return write!(f, "nonfinite hp sample at x = {x} ({side:?})");
            },
            | Self::NonFiniteEstimate => "nonfinite hp quadrature estimate",
            | Self::Cancelled => "hp quadrature cancelled",
        })
    }
}

impl std::error::Error for HpError {}

/// Integrates a finite-valued function on a closed interval with adaptive
/// Clenshaw–Curtis degree doubling and bisection.
///
/// Reversed bounds negate the
/// result. Equal bounds require no evaluations. Samples are reused, so the
/// function must give the same value at a given coordinate throughout the call.
///
/// The initial degree-16 grid includes both endpoints and two independent
/// probes (19 calls). Raising degree `n` to `2n` costs `n` new calls. Splitting
/// costs 32 calls, reusing the endpoints, midpoint and both probes. Smooth
/// panels can reach degree 128 before splitting. Refinement is best-first
/// and never begins a batch exceeding `max_evaluations`. Each batch freezes
/// up to 32 panels in priority order, stopping when their current indicators
/// cover the excess above tolerance. Results are committed in frozen order.
///
/// Convergence requires the summed absolute error indicators to be at most
/// `max(abs_tol, rel_tol * |value|)`. Each indicator uses the integral and
/// Chebyshev-weighted RMS differences of the two nested interpolants, probe
/// residuals and a roundoff floor. These are heuristic estimates. A feature
/// missed by all samples can remain undetected. For singular endpoints use
/// [`super::tanh_sinh`].
///
/// # Errors
/// Returns [`HpError`] on invalid bounds or tolerances, an insufficient
/// initial budget or grid resolution, nonfinite data or cancellation. Later
/// exhaustion returns a report with `integral.converged == false`.
pub fn integrate_hp(
    mut f: impl FnMut(f64) -> f64,
    a: f64,
    b: f64,
    abs_tol: f64,
    rel_tol: f64,
    max_evaluations: usize,
) -> Result<HpReport, HpError> {
    integrate_hp_breakpoints(|x, _| f(x), a, b, &[], abs_tol, rel_tol, max_evaluations)
}

/// [`integrate_hp`] with concurrent evaluation of new nodes across a frozen
/// batch of panels, followed by parallel transforms and error estimation.
///
/// The partition, arithmetic and report for a pure callback are independent
/// of the worker count.
///
/// # Errors
/// Same conditions as [`integrate_hp`]. When several samples fail in a
/// batch, the lowest failing index in serial order is reported.
pub fn integrate_hp_par(
    f: impl Fn(f64) -> f64 + Sync,
    a: f64,
    b: f64,
    abs_tol: f64,
    rel_tol: f64,
    max_evaluations: usize,
) -> Result<HpReport, HpError> {
    integrate_hp_breakpoints_par(|x, _| f(x), a, b, &[], abs_tol, rel_tol, max_evaluations)
}

/// Limit requested by a breakpoint-aware Clenshaw–Curtis rule. Directions
/// refer to increasing coordinates even for reversed integration limits.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum HpSide {
    /// Ordinary value inside one of the initial subintervals.
    Interior,
    /// Limit from smaller coordinates at a subinterval's upper endpoint.
    FromLeft,
    /// Limit from larger coordinates at a subinterval's lower endpoint.
    FromRight,
}

/// [`integrate_hp`] split at known jumps or kinks.
///
/// Provide strictly
/// increasing, interior breakpoints regardless of the orientation of `[a,b]`.
/// Each breakpoint is sampled twice, using the two finite one-sided limits.
/// The outer endpoints use the limit from inside the domain. New bisections
/// inherit ordinary interior samples, so list every known jump explicitly.
///
/// The initial partition costs `19 * (breakpoints.len() + 1)` calls for
/// unequal bounds. All panels share one error sum, priority queue and
/// evaluation budget. Convergence is tested against the signed total
/// integral's magnitude, including cancellation between subintervals.
///
/// # Errors
/// Same conditions as [`integrate_hp`], plus [`HpError::InvalidBreakpoints`]
/// when the initial partition is malformed.
pub fn integrate_hp_breakpoints(
    mut f: impl FnMut(f64, HpSide) -> f64,
    a: f64,
    b: f64,
    breakpoints: &[f64],
    abs_tol: f64,
    rel_tol: f64,
    max_evaluations: usize,
) -> Result<HpReport, HpError> {
    solve(
        |nodes| nodes.iter().map(|&node| sample(&mut f, node)).collect(),
        (a, b),
        breakpoints,
        (abs_tol, rel_tol),
        max_evaluations,
        false,
    )
}

/// [`integrate_hp_breakpoints`] with concurrent sampling and panel analysis.
/// The callback must be pure for worker-count-independent results.
///
/// # Errors
/// Same conditions as [`integrate_hp_breakpoints`]. A failing batch reports
/// the first failed sample in serial order.
pub fn integrate_hp_breakpoints_par(
    f: impl Fn(f64, HpSide) -> f64 + Sync,
    a: f64,
    b: f64,
    breakpoints: &[f64],
    abs_tol: f64,
    rel_tol: f64,
    max_evaluations: usize,
) -> Result<HpReport, HpError> {
    solve(
        |nodes| try_map_indexed(nodes.len(), 2, |i| sample(&f, nodes[i])),
        (a, b),
        breakpoints,
        (abs_tol, rel_tol),
        max_evaluations,
        true,
    )
}

#[derive(Clone, Copy)]
struct Node {
    x: f64,
    side: HpSide,
}

impl Node {
    const fn interior(x: f64) -> Self {
        Self {
            x,
            side: HpSide::Interior,
        }
    }
}

fn sample(
    mut f: impl FnMut(f64, HpSide) -> f64,
    Node { x, side }: Node,
) -> Result<f64, HpError> {
    if crate::cancellation::is_cancelled() {
        return Err(HpError::Cancelled);
    }
    let y = f(x, side);
    if y.is_finite() {
        Ok(y)
    } else {
        Err(HpError::NonFiniteSample { x, side })
    }
}

#[derive(Clone, Copy)]
struct Probe {
    x: f64,
    y: f64,
}

struct Samples {
    // Descending physical coordinates, in ChebSeries order.
    values: Vec<f64>,
    // Ascending physical coordinates, shared with the left/right children.
    probes: [Probe; 2],
}

impl Samples {
    const fn degree(&self) -> usize {
        self.values.len() - 1
    }
}

// Use the actual coordinate of an inherited probe. Its rounded value may
// differ from a freshly mapped third of the rounded child interval.
pub(super) fn normalized(
    x: f64,
    lo: f64,
    hi: f64,
) -> f64 {
    let width = hi - lo;
    if width.is_finite() {
        ((x - lo) - (hi - x)) / width
    } else {
        let (mid, half) = rule_interval(lo, hi);
        (x - mid) / half
    }
}

fn probe_nodes(
    lo: f64,
    hi: f64,
) -> [f64; 2] {
    let (mid, half) = rule_interval(lo, hi);
    let width = hi - lo;
    if width.is_subnormal() || width < mid.abs() {
        [
            (1.0_f64 / 3.0).mul_add(width, lo),
            (2.0_f64 / 3.0).mul_add(width, lo),
        ]
    } else {
        [mid - half / 3.0, mid + half / 3.0]
    }
}

// Validate the entire stencil before invoking the callback on any of it.
fn grid(
    lo: f64,
    hi: f64,
    n: usize,
    [left, right]: [f64; 2],
) -> Option<Vec<f64>> {
    let mid = f64::midpoint(lo, hi);
    if !(lo < left && left < mid && mid < right && right < hi) {
        return None;
    }
    let nodes = chebyshev_points(n, lo, hi);
    if nodes.windows(2).any(|p| p[0] <= p[1])
        || nodes
            .iter()
            .any(|&x| exact_eq(x, left) || exact_eq(x, right))
    {
        return None;
    }
    Some(nodes)
}

// Normalise before the DCT, then restore the physical sample and interval
// scales together. Neither a subnormal ordinate on a huge interval nor the
// difference of opposite finite extremes should be lost before multiplication.
fn physical(
    mean: f64,
    scale: f64,
    lo: f64,
    hi: f64,
) -> f64 {
    let width = hi - lo;
    let (span, factor) = if width.is_finite() {
        (width, 1.0)
    } else {
        (0.5 * hi - 0.5 * lo, 2.0)
    };
    let product = span * scale;
    if product.is_normal() {
        (mean * product) * factor
    } else if span > scale {
        ((mean * span) * scale) * factor
    } else {
        ((mean * scale) * span) * factor
    }
}

// RMS with respect to dt / (pi sqrt(1 - t^2)). Orthogonality gives a unit
// weight for each pair of aliased nonconstant modes and 3/2 for T_n - T_0.
fn discrepancies(c: &[f64]) -> (f64, f64, f64) {
    let n = c.len() - 1;
    let m = n / 2;
    let moment = |j: usize| 1.0 / (1.0 - (j * j) as f64);
    let mut mean = 0.0;
    let mut fine = 1.5 * c[n] * c[n];
    for j in m + 1..=n {
        if j.is_multiple_of(2) {
            mean += c[j] * (moment(j) - moment(n - j));
        }
        if j < n {
            fine += c[j] * c[j];
        }
    }
    let mut coarse = 1.5 * c[m] * c[m];
    for j in m / 2 + 1..m {
        let folded = c[j] + c[n - j];
        coarse += folded * folded;
    }
    (mean.abs(), fine.sqrt(), coarse.sqrt())
}

#[derive(Clone, Copy)]
enum Action {
    Raise,
    Split,
    Freeze,
}

fn estimate(
    lo: f64,
    hi: f64,
    samples: &Samples,
) -> Result<(Estimate, Action), HpError> {
    let scale = samples
        .values
        .iter()
        .copied()
        .chain(samples.probes.map(|p| p.y))
        .map(f64::abs)
        .fold(0.0_f64, f64::max);
    if scale == 0.0 {
        return Ok((Estimate::default(), Action::Freeze));
    }

    let scaled: Vec<_> = samples.values.iter().map(|&v| v / scale).collect();
    let series = ChebSeries::from_values(&scaled, -1.0, 1.0);
    let (difference, fine, coarse) = discrepancies(&series.coeffs);
    let residual = samples
        .probes
        .iter()
        .map(|p| (clenshaw(&series.coeffs, normalized(p.x, lo, hi)) - p.y / scale).abs())
        .fold(0.0_f64, f64::max);

    let indicator = difference.max(fine).max(residual);
    let value = physical(0.5 * series.definite_integral(), scale, lo, hi);
    let error = physical(indicator.max(NOISE), scale, lo, hi).max(f64::from_bits(1));
    if !(value.is_finite() && error.is_finite()) {
        return Err(HpError::NonFiniteEstimate);
    }
    // A rapid drop favours degree refinement. A sharp *increase* also
    // warrants a finer grid: a sparse high mode can fold to a constant on
    // both previous grids (T_(2n) is the extreme case). The probes expose
    // that ambiguity. Persistent broadband tails instead force bisection.
    let decaying = fine.max(residual) <= 0.25 * coarse;
    let aliased = fine.max(residual) >= 4.0 * coarse.max(NOISE);
    let action = if indicator <= NOISE {
        Action::Freeze
    } else if samples.degree() < MAX_DEGREE && (decaying || aliased) {
        Action::Raise
    } else {
        Action::Split
    };
    Ok((Estimate { value, error }, action))
}

type Values = Result<Vec<f64>, HpError>;
type Active = Panel<(Samples, Action)>;

// Refinement has two independent parallel stages. The first visits every
// missing coordinate once. The second reconstructs complete stencils by
// reading disjoint slices of the resulting vector and computes each DCT.
// Only installation into the ordered reduction tree mutates shared state.
enum Seed {
    Initial,
    Raised(Samples),
    Child {
        endpoints: [f64; 2],
        inherited: Probe,
        is_left: bool,
    },
}

struct Stencil {
    start: usize,
    leaf: usize,
    lo: f64,
    hi: f64,
    seed: Seed,
}

impl Stencil {
    fn assemble(
        &self,
        nodes: &[Node],
        values: &[f64],
    ) -> Samples {
        let added = &values[self.start..];
        let probe = |i: usize| {
            Probe {
                x: nodes[self.start + i].x,
                y: added[i],
            }
        };
        match &self.seed {
            | Seed::Initial => {
                Samples {
                    values: added[..=BASE].to_vec(),
                    probes: [probe(BASE + 1), probe(BASE + 2)],
                }
            },
            | Seed::Raised(old) => {
                let values = (0..=2 * old.degree())
                    .map(|k| {
                        if k.is_multiple_of(2) {
                            old.values[k / 2]
                        } else {
                            added[k / 2]
                        }
                    })
                    .collect();
                Samples {
                    values,
                    probes: old.probes,
                }
            },
            | Seed::Child {
                endpoints: [lo, hi],
                inherited,
                is_left,
            } => {
                let mut values = Vec::with_capacity(BASE + 1);
                values.push(*hi);
                values.extend_from_slice(&added[..BASE - 1]);
                values.push(*lo);
                let outer = probe(BASE - 1);
                let probes = if *is_left {
                    [outer, *inherited]
                } else {
                    [*inherited, outer]
                };
                Samples { values, probes }
            },
        }
    }
}

#[derive(Default)]
struct Batch {
    nodes: Vec<Node>,
    stencils: Vec<Stencil>,
    splits: usize,
    raises: usize,
}

impl Batch {
    fn initial(
        &mut self,
        leaf: usize,
        lo: f64,
        hi: f64,
    ) -> Result<(), HpError> {
        let probes = probe_nodes(lo, hi);
        let grid = grid(lo, hi, BASE, probes).ok_or(HpError::InitialResolution)?;
        let start = self.nodes.len();
        self.nodes.extend(grid.into_iter().map(Node::interior));
        self.nodes[start].side = HpSide::FromLeft;
        self.nodes[start + BASE].side = HpSide::FromRight;
        self.nodes.extend(probes.map(Node::interior));
        self.stencils.push(Stencil {
            start,
            leaf,
            lo,
            hi,
            seed: Seed::Initial,
        });
        Ok(())
    }

    // A degree raise can run out of representable nodes before base-degree
    // children do. In that case try the split before freezing this leaf.
    fn plan(
        &mut self,
        panel: Active,
        next_leaf: usize,
        remaining: usize,
    ) -> Result<(), Rejected> {
        let Active { lo, hi, leaf, .. } = panel;
        let (old, action) = &panel.data;
        let start = self.nodes.len();
        if matches!(action, Action::Raise)
            && let Some(nodes) = grid(lo, hi, 2 * old.degree(), old.probes.map(|p| p.x))
        {
            if old.degree() > remaining {
                return Err(Rejected::Limit(panel));
            }
            self.nodes
                .extend(nodes.into_iter().skip(1).step_by(2).map(Node::interior));
            self.stencils.push(Stencil {
                start,
                leaf,
                lo,
                hi,
                seed: Seed::Raised(panel.data.0),
            });
            self.raises += 1;
            return Ok(());
        }
        let mid = f64::midpoint(lo, hi);
        let [left, right] = old.probes;
        let x = probe_nodes(lo, mid)[0];
        let y = probe_nodes(mid, hi)[1];
        let l = grid(lo, mid, BASE, [x, left.x]).ok_or(Rejected::Resolution)?;
        let r = grid(mid, hi, BASE, [right.x, y]).ok_or(Rejected::Resolution)?;
        if SPLIT_COST > remaining {
            return Err(Rejected::Limit(panel));
        }
        let n = old.degree();
        let center = old.values[n / 2];
        for (nodes, outer, stencil) in [
            (
                l,
                x,
                Stencil {
                    start,
                    leaf,
                    lo,
                    hi: mid,
                    seed: Seed::Child {
                        endpoints: [old.values[n], center],
                        inherited: left,
                        is_left: true,
                    },
                },
            ),
            (
                r,
                y,
                Stencil {
                    start: start + BASE,
                    leaf: next_leaf,
                    lo: mid,
                    hi,
                    seed: Seed::Child {
                        endpoints: [center, old.values[0]],
                        inherited: right,
                        is_left: false,
                    },
                },
            ),
        ] {
            self.nodes
                .extend(nodes[1..BASE].iter().copied().map(Node::interior));
            self.nodes.push(Node::interior(outer));
            self.stencils.push(stencil);
        }
        self.splits += 1;
        Ok(())
    }
}

enum Rejected {
    Limit(Active),
    Resolution,
}

struct Partition {
    totals: Totals,
    queue: BinaryHeap<Active>,
    exhausted: HpStop,
    evaluations: usize,
    peak_degree: usize,
    degree_doublings: usize,
    refinement_batches: usize,
    peak_batch_panels: usize,
}

impl Partition {
    fn commit(
        &mut self,
        batch: Batch,
        evaluate: &mut impl FnMut(&[Node]) -> Values,
        parallel: bool,
    ) -> Result<(), HpError> {
        let values = evaluate(&batch.nodes)?;
        let score = |i: usize| {
            if crate::cancellation::is_cancelled() {
                return Err(HpError::Cancelled);
            }
            let stencil = &batch.stencils[i];
            let samples = stencil.assemble(&batch.nodes, &values);
            let (local, action) = estimate(stencil.lo, stencil.hi, &samples)?;
            Ok((samples, local, action))
        };
        let scored = if parallel {
            try_map_indexed(batch.stencils.len(), 2, score)?
        } else {
            (0..batch.stencils.len())
                .map(score)
                .collect::<Result<Vec<_>, _>>()?
        };
        for (stencil, (samples, local, action)) in batch.stencils.into_iter().zip(scored) {
            let Stencil { leaf, lo, hi, .. } = stencil;
            self.peak_degree = self.peak_degree.max(samples.degree());
            if leaf == self.totals.leaves {
                self.totals.push(local);
            } else {
                self.totals.set(leaf, local);
            }
            if !matches!(action, Action::Freeze) {
                self.queue.push(Panel {
                    lo,
                    hi,
                    leaf,
                    error: local.error,
                    data: (samples, action),
                });
            }
        }
        self.evaluations += values.len();
        self.degree_doublings += batch.raises;
        let width = batch.raises + batch.splits;
        if width > 0 {
            self.refinement_batches += 1;
            self.peak_batch_panels = self.peak_batch_panels.max(width);
        }
        Ok(())
    }

    // Freeze the shortest descending-error prefix whose *old* indicators
    // cover the excess E - tolerance. An untouched panel cannot contribute
    // to the reduction in this batch. The fixed cap bounds speculative work
    // and scratch independently of worker count. Recheck the new total even
    // when the prefix was truncated by the budget.
    fn frontier(
        &mut self,
        excess: f64,
        remaining: usize,
    ) -> Result<Batch, HpStop> {
        let mut batch = Batch::default();
        let mut covered = 0.0;
        while covered < excess && batch.raises + batch.splits < BATCH_WIDTH {
            let Some(panel) = self.queue.pop() else {
                break;
            };
            let error = panel.error;
            match batch.plan(
                panel,
                self.totals.leaves + batch.splits,
                remaining - batch.nodes.len(),
            ) {
                | Ok(()) => covered += error,
                | Err(Rejected::Resolution) => self.exhausted = HpStop::Resolution,
                | Err(Rejected::Limit(panel)) => {
                    self.queue.push(panel);
                    if batch.nodes.is_empty() {
                        return Err(HpStop::EvaluationLimit);
                    }
                    break;
                },
            }
        }
        if batch.nodes.is_empty() {
            Err(self.exhausted)
        } else {
            Ok(batch)
        }
    }
}

fn solve(
    mut evaluate: impl FnMut(&[Node]) -> Values,
    (a, b): (f64, f64),
    breakpoints: &[f64],
    (abs_tol, rel_tol): (f64, f64),
    max_evaluations: usize,
    parallel: bool,
) -> Result<HpReport, HpError> {
    if !(a.is_finite() && b.is_finite()) {
        return Err(HpError::InvalidInterval);
    }
    if !(abs_tol.is_finite()
        && rel_tol.is_finite()
        && abs_tol >= 0.0
        && rel_tol >= 0.0
        && (abs_tol > 0.0 || rel_tol > 0.0))
    {
        return Err(HpError::InvalidTolerance);
    }
    let (lo, hi) = (a.min(b), a.max(b));
    if breakpoints.iter().any(|&x| !(lo < x && x < hi))
        || breakpoints.windows(2).any(|p| p[0] >= p[1])
    {
        return Err(HpError::InvalidBreakpoints);
    }
    let mut partition = Partition {
        totals: Totals::new(),
        queue: BinaryHeap::new(),
        exhausted: HpStop::Roundoff,
        evaluations: 0,
        peak_degree: 0,
        degree_doublings: 0,
        refinement_batches: 0,
        peak_batch_panels: 0,
    };
    if !exact_eq(a, b) {
        if breakpoints.len() + 1 > max_evaluations / INITIAL_COST {
            return Err(HpError::InitialBudget);
        }
        let mut batch = Batch::default();
        let mut start = lo;
        for (leaf, end) in breakpoints.iter().copied().chain([hi]).enumerate() {
            batch.initial(leaf, start, end)?;
            start = end;
            if batch.stencils.len() == BATCH_WIDTH || leaf == breakpoints.len() {
                partition.commit(std::mem::take(&mut batch), &mut evaluate, parallel)?;
            }
        }
    }
    let (integral, stop) = loop {
        if crate::cancellation::is_cancelled() {
            return Err(HpError::Cancelled);
        }
        let mut total = partition.totals.combined();
        if !(total.value.is_finite() && total.error.is_finite()) {
            return Err(HpError::NonFiniteEstimate);
        }
        if a > b {
            total.value = -total.value;
        }
        let tolerance = abs_tol.max(rel_tol * total.value.abs());
        let integral = total.integral(partition.evaluations, tolerance);
        if integral.converged {
            break (integral, HpStop::Converged);
        }
        match partition.frontier(
            total.error - tolerance,
            max_evaluations - partition.evaluations,
        ) {
            | Ok(batch) => partition.commit(batch, &mut evaluate, parallel)?,
            | Err(reason) => break (integral, reason),
        }
    };
    Ok(HpReport {
        integral,
        stop,
        panels: partition.totals.leaves,
        degree_doublings: partition.degree_doublings,
        peak_degree: partition.peak_degree,
        refinement_batches: partition.refinement_batches,
        peak_batch_panels: partition.peak_batch_panels,
    })
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeSet;
    use std::sync::Arc;
    use std::sync::atomic::AtomicBool;
    use std::sync::atomic::Ordering;

    use super::*;

    #[test]
    fn folding_matches_three_independent_interpolants() {
        let series = |n| {
            let values: Vec<_> = chebyshev_points(n, -1.0, 1.0)
                .into_iter()
                .map(|x| (23.0 * x).cos() + (x + 0.1).abs())
                .collect();
            ChebSeries::from_values(&values, -1.0, 1.0)
        };
        let norm = |a: &ChebSeries, b: &ChebSeries| {
            a.coeffs
                .iter()
                .enumerate()
                .map(|(i, &v)| {
                    let d = v - b.coeffs.get(i).copied().unwrap_or(0.0);
                    if i == 0 { d * d } else { 0.5 * d * d }
                })
                .sum::<f64>()
                .sqrt()
        };
        for degree in [16, 32, 64, 128] {
            let a = series(degree);
            let b = series(degree / 2);
            let c = series(degree / 4);
            let (mean, fine, coarse) = discrepancies(&a.coeffs);
            let diff = (a.definite_integral() - b.definite_integral()).abs();
            assert!((2.0 * mean - diff).abs() < 3e-15);
            assert!((fine - norm(&a, &b)).abs() < 3e-15);
            assert!((coarse - norm(&b, &c)).abs() < 3e-15);
        }
    }

    #[test]
    fn degree_and_split_reuse_samples_and_respect_atomic_budgets() -> Result<(), HpError> {
        for (f, limit, panels, doublings, exact) in [
            (f64::exp as fn(f64) -> f64, 35, 1, 1, 2.0 * 1.0_f64.sinh()),
            (f64::abs, 51, 2, 0, 1.0),
        ] {
            let mut seen = BTreeSet::new();
            let report = integrate_hp(
                |x| {
                    assert!(seen.insert(x.to_bits()), "duplicate callback at {x}");
                    f(x)
                },
                -1.0,
                1.0,
                1e-12,
                1e-12,
                limit,
            )?;
            assert_eq!(report.integral.evaluations, seen.len());
            assert_eq!(report.integral.evaluations, limit);
            assert_eq!(report.panels, panels);
            assert_eq!(report.degree_doublings, doublings);
            assert_eq!(report.stop, HpStop::Converged);
            assert!((report.integral.value - exact).abs() < 1e-13);

            let mut calls = 0;
            let short = integrate_hp(
                |x| {
                    calls += 1;
                    f(x)
                },
                -1.0,
                1.0,
                1e-12,
                1e-12,
                limit - 1,
            )?;
            assert_eq!(short.stop, HpStop::EvaluationLimit);
            assert!(!short.integral.converged);
            assert_eq!(short.integral.evaluations, INITIAL_COST);
            assert_eq!(calls, INITIAL_COST);
        }
        Ok(())
    }

    #[test]
    fn probes_expose_modes_aliasing_to_a_constant() -> Result<(), HpError> {
        for degree in [32, 64] {
            let t = |x: f64| (f64::from(degree) * x.acos()).cos();
            let aliased = integrate_hp(t, -1.0, 1.0, 1e-11, 0.0, INITIAL_COST)?;
            // All Lobatto values are one, while the probes disagree.
            assert!((aliased.integral.value - 2.0).abs() < 1e-13);
            assert!(!aliased.integral.converged);
            assert!(aliased.integral.error > 0.1);
            let exact = 2.0 / (1.0 - f64::from(degree * degree));
            let report = integrate_hp(t, -1.0, 1.0, 1e-11, 0.0, 131)?;
            assert!(report.integral.converged);
            assert_eq!(report.panels, 1);
            assert!((report.integral.value - exact).abs() < 1e-13);
        }
        Ok(())
    }

    #[test]
    fn mixed_refinement_is_deterministic_for_both_orientations() -> Result<(), HpError> {
        let serial = integrate_hp(f64::sqrt, 0.0, 1.0, 1e-11, 0.0, 4096)?;
        assert!(serial.integral.converged);
        assert!(serial.panels > 1 && serial.degree_doublings > 0);
        assert!((serial.integral.value - 2.0 / 3.0).abs() < 1e-11);
        for workers in [1, 4] {
            let mut reversed = crate::execution::with_scoped_pool(Some(workers), || {
                integrate_hp_par(f64::sqrt, 1.0, 0.0, 1e-11, 0.0, 4096)
            })?;
            reversed.integral.value = -reversed.integral.value;
            assert_eq!(reversed, serial);
        }
        Ok(())
    }

    #[test]
    fn one_sided_samples_remain_oriented_and_share_one_tolerance() -> Result<(), HpError> {
        let mut sides = Vec::new();
        let report = integrate_hp_breakpoints(
            |x, side| {
                if exact_eq(x, 0.0) {
                    sides.push(side);
                }
                if x < 0.0 || (exact_eq(x, 0.0) && side == HpSide::FromLeft) {
                    2.0
                } else {
                    -1.0
                }
            },
            2.0,
            -1.0,
            &[0.0],
            0.0,
            1e-8,
            38,
        )?;
        assert_eq!(sides, [HpSide::FromLeft, HpSide::FromRight]);
        assert_eq!(report.integral.evaluations, 38);
        assert!(exact_eq(report.integral.value, 0.0));
        // Each separate panel would satisfy the relative tolerance, but
        // their exact cancellation gives a global tolerance of zero.
        assert_eq!(report.stop, HpStop::Roundoff);
        assert!(!report.integral.converged);
        let invalid = |_, _| -> f64 { panic!("no samples expected") };
        for breaks in [&[0.0, 0.0], &[0.0, -0.5], &[0.0, 2.0], &[0.0, f64::NAN]] {
            assert_eq!(
                integrate_hp_breakpoints(invalid, 2.0, -1.0, breaks, 1.0, 0.0, 100),
                Err(HpError::InvalidBreakpoints)
            );
        }
        assert_eq!(
            integrate_hp_breakpoints(invalid, 2.0, -1.0, &[0.0], 1.0, 0.0, 37),
            Err(HpError::InitialBudget)
        );
        Ok(())
    }

    #[test]
    fn one_batch_can_mix_degrees_and_splits_across_a_jump() -> Result<(), HpError> {
        let f = |x: f64, side| {
            if x < 1.0 || (exact_eq(x, 1.0) && side == HpSide::FromLeft) {
                x.exp()
            } else {
                (x - 2.0).abs()
            }
        };
        let report = integrate_hp_breakpoints(f, -1.0, 3.0, &[1.0], 1e-12, 0.0, 86)?;
        assert_eq!(report.stop, HpStop::Converged);
        assert_eq!(report.panels, 3);
        assert_eq!(report.peak_batch_panels, 2);
        assert_eq!(report.refinement_batches, 1);
        assert_eq!(report.degree_doublings, 1);
        assert_eq!(
            report.integral.evaluations,
            2 * INITIAL_COST + BASE + SPLIT_COST
        );
        assert!((report.integral.value - (2.0 * 1.0_f64.sinh() + 1.0)).abs() < 1e-12);
        let parallel = integrate_hp_breakpoints_par(f, -1.0, 3.0, &[1.0], 1e-12, 0.0, 86)?;
        assert_eq!(parallel, report);
        Ok(())
    }

    #[test]
    fn frozen_frontier_is_bounded_reproducible_and_budgeted() -> Result<(), HpError> {
        let breaks: Vec<_> = (1..40).map(f64::from).collect();
        let f = |x: f64, _| (x.fract() - 0.5).abs();
        for splits in [3, 40] {
            let budget = 40 * INITIAL_COST + splits * SPLIT_COST;
            let report = integrate_hp_breakpoints(f, 0.0, 40.0, &breaks, 1e-10, 0.0, budget)?;
            assert_eq!(report.integral.evaluations, budget);
            assert_eq!(report.panels, 40 + splits);
            assert_eq!(report.peak_batch_panels, BATCH_WIDTH.min(splits));
            assert_eq!(report.refinement_batches, splits.div_ceil(BATCH_WIDTH));
            if splits == 40 {
                assert_eq!(report.stop, HpStop::Converged);
                assert!((report.integral.value - 10.0).abs() < 1e-11);
            } else {
                assert_eq!(report.stop, HpStop::EvaluationLimit);
            }
            for workers in [1, 4] {
                let parallel = crate::execution::with_scoped_pool(Some(workers), || {
                    integrate_hp_breakpoints_par(f, 0.0, 40.0, &breaks, 1e-10, 0.0, budget)
                })?;
                assert_eq!(parallel, report);
            }
        }
        Ok(())
    }

    #[test]
    fn invalid_inputs_never_call_the_integrand() -> Result<(), HpError> {
        let unreachable = |_| -> f64 { panic!("no samples expected") };
        assert_eq!(
            integrate_hp(unreachable, 0.0, f64::INFINITY, 1.0, 0.0, 100),
            Err(HpError::InvalidInterval)
        );
        assert_eq!(
            integrate_hp(unreachable, f64::NAN, 1.0, 1.0, 0.0, 100),
            Err(HpError::InvalidInterval)
        );
        for tol in [-1.0, 0.0, f64::INFINITY, f64::NAN] {
            assert_eq!(
                integrate_hp(unreachable, 0.0, 1.0, tol, 0.0, 100),
                Err(HpError::InvalidTolerance)
            );
        }
        assert_eq!(
            integrate_hp(unreachable, 0.0, 1.0, 1.0, 0.0, 18),
            Err(HpError::InitialBudget)
        );
        assert_eq!(
            integrate_hp(unreachable, 1.0, 1.0_f64.next_up(), 1.0, 0.0, 100),
            Err(HpError::InitialResolution)
        );
        let empty = integrate_hp(unreachable, 1.0, 1.0, 1.0, 0.0, 0)?;
        assert!(empty.integral.converged);
        assert_eq!(empty.integral.evaluations, 0);
        assert_eq!(empty.panels, 0);
        Ok(())
    }

    #[test]
    fn narrow_intervals_overflow_and_roundoff_are_distinguished() -> Result<(), HpError> {
        let lo = 2.0_f64.powi(50);
        let hi = lo + 16.0;
        let narrow = integrate_hp(|x| (x - lo).sqrt(), lo, hi, 1e-13, 0.0, 1000)?;
        assert_eq!(narrow.stop, HpStop::Resolution);
        assert!(!narrow.integral.converged);
        assert!(narrow.integral.value.is_finite() && narrow.integral.error > 0.0);
        let wide = integrate_hp(|_| f64::MAX.recip(), -f64::MAX, f64::MAX, 1e-12, 0.0, 19)?;
        assert!((wide.integral.value - 2.0).abs() < 1e-14);
        assert!(wide.integral.converged);
        let tiny = integrate_hp(|_| f64::MAX, 0.0, f64::from_bits(256), 1e-24, 0.0, 19)?;
        assert_eq!(
            tiny.integral.value.to_bits(),
            (f64::MAX * f64::from_bits(256)).to_bits()
        );
        let floor = integrate_hp(|_| 1.0, 0.0, 1.0, 1e-30, 0.0, 100)?;
        assert_eq!(floor.stop, HpStop::Roundoff);
        assert!(!floor.integral.converged);
        assert_eq!(
            integrate_hp(|_| f64::MAX, 0.0, 2.0, 1e-12, 0.0, 19),
            Err(HpError::NonFiniteEstimate)
        );
        Ok(())
    }

    #[test]
    fn nonfinite_data_and_cancellation_stop_refinement() {
        let bad = |x: f64| if x.abs() > 0.9 { f64::NAN } else { x };
        let expected = Err(HpError::NonFiniteSample {
            x: 1.0,
            side: HpSide::FromLeft,
        });
        assert_eq!(integrate_hp(bad, -1.0, 1.0, 1e-12, 0.0, 100), expected);
        assert_eq!(integrate_hp_par(bad, -1.0, 1.0, 1e-12, 0.0, 100), expected);

        let flag = Arc::new(AtomicBool::new(false));
        let _scope = crate::cancellation::install(Arc::clone(&flag));
        let mut calls = 0;
        let result = integrate_hp(
            |x| {
                calls += 1;
                flag.store(true, Ordering::Relaxed);
                x
            },
            0.0,
            1.0,
            1e-12,
            0.0,
            100,
        );
        assert_eq!(result, Err(HpError::Cancelled));
        assert_eq!(calls, 1);
    }
}
