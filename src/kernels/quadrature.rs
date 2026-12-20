//! Adaptive Gauss-Kronrod, double-exponential, Clenshaw-Curtis, Filon and multi-dimensional quadrature.
//!
//! # Advanced quadrature
//!
//! * adaptive Gauss-Kronrod (G7K15 and G10K21) with error control,
//!   user-specified interior breakpoints, and infinite ranges via variable transformations;
//! * double-exponential rules (tanh-sinh, exp-sinh, sinh-sinh) for endpoint
//!   singularities and infinite ranges;
//! * fixed and adaptive Clenshaw–Curtis rules, including guarded degree
//!   refinement and bisection with a shared sample budget ([`integrate_hp`]);
//! * Filon-type quadrature for oscillatory integrands;
//! * tensor-product Filon 2-D rules for a linear phase ([`filon2d`],
//!   [`filon2d_complex`]) and a general-phase fallback ([`oscillatory2d`]);
//! * multi-dimensional integration: nested adaptive Gauss-Kronrod, plain
//!   Monte Carlo, variance-reduced Monte Carlo (antithetic variates,
//!   stratification, Gaussian importance sampling) and quasi-Monte Carlo
//!   with Halton and Sobol sequences;
//! * dimension-adaptive Smolyak sparse grids with off-grid residual checks
//!   ([`cubature_smolyak`], [`cubature_smolyak_par`]);
//! * adaptive Genz-Malik cubature (embedded degree 7/5 rule,
//!   error-driven subdivision) on hyperrectangles.
//!
//! Everything is deterministic: random sampling uses a seeded generator.
//!
//! Parallelism (for `Sync` integrands, bit-identical to the serial rules unless stated):
//! [`gk_panel_par`] / [`integrate_gk_par`] evaluate the nodes of a panel concurrently,
//! [`cubature_nested_par`] the inner integrals of the outer panel, and [`quasi_monte_carlo_par`] /
//! [`monte_carlo_par`] sum fixed blocks of 4096 points concurrently (block sums added in block
//! order; deterministic for every thread count, but a different summation order / sample stream
//! than the serial functions).
//!
//! # Limitations
//!
//! Adaptive error control is available in one dimension ([`integrate_gk`],
//! [`tanh_sinh`], [`exp_sinh`], [`sinh_sinh`], [`integrate_hp`]) and on
//! axis-aligned boxes ([`cubature_genz_malik`], [`cubature_nested`],
//! [`cubature_smolyak`]). The following remain true.
//!
//! * There is no adaptive rule on a ball or an implicitly defined region.
//!   [`integrate_triangle`] adaptively
//!   bisects a triangle (the degree-five Dunavant panel with an embedded
//!   degree-two estimate, four-way refinement), with the same
//!   heuristic-not-enclosure contract as the box cubature. Higher-dimensional
//!   simplices are supported by [`crate::kernels::simplex_quadrature`]. Map other regions
//!   to a box or a triangle and supply the Jacobian, or use
//!   [`quasi_monte_carlo`]; the cubature rules accept a box only.
//! * [`cubature_genz_malik`] halves one axis per split and evaluates the
//!   `2^n` corners of every region, so its cost per region is exponential in
//!   the dimension. It is capped at 20 dimensions and practical for 2 to 8;
//!   a feature that is narrow along several axes needs many regions.
//! * The region estimate is the embedded degree-5/7 difference, a heuristic
//!   and not a rigorous bound. On the reference problems it is conservative
//!   (the actual error is 0.001 to 0.15 of the estimate at `rel_tol = 1e-8`),
//!   but a converged result means "the estimate is below the tolerance", not
//!   "the error is proven below it". This module provides no enclosure.
//! * On smooth integrands a fixed tensor-product Gauss rule is cheaper:
//!   `exp(-100(x^2+y^2))` on `[0, 1]^2` reaches 1e-8 with a 32x32 rule
//!   (1,024 evaluations), while the adaptive rule needs 10,506, because it
//!   pays for the partition bookkeeping and for the 17-point rule in every
//!   region. The adaptive win appears at singularities: `1/sqrt(x+y)` needs
//!   10,676 evaluations against 262,144 for the 512x512 tensor rule, and
//!   `(xy)^(-1/2)` 228,412 against more than 1,048,576 (the 1024x1024 rule
//!   is still at 8.5e-4 relative error).
//! * The 2-D Filon rules ([`filon2d`], [`filon2d_complex`]) are
//!   moment-corrected for a *linear* phase `omega (a x + b y)` only: the
//!   amplitude is interpolated by a quadratic on every double panel and each
//!   moment is exact, so the rule is exact for a quadratic amplitude and
//!   third-order in the panel width otherwise. The reported error is the
//!   difference between the last two panel refinements, a heuristic rather
//!   than an enclosure. A nonlinear phase must go through [`oscillatory2d`],
//!   which integrates the oscillating integrand with adaptive Genz-Malik
//!   cubature: it is reliable while the partition resolves the oscillation but
//!   its cost grows with the frequency. For differentiable phases see
//!   [`crate::kernels::oscillatory::levin_2d`].
//! * [`tanh_sinh`] estimates unresolved algebraic and power-logarithmic
//!   endpoint tails from geometric probes. A change of asymptote below the
//!   probe scale cannot be detected from those samples.
//! * The Monte Carlo rules are deterministic for a fixed seed, but their
//!   error is statistical and not controlled by a tolerance; the reported
//!   error is a sample standard error, not an enclosure. Variance reduction
//!   lowers the constant of the `1/sqrt(n)` rate and not the rate itself.
//!   Antithetic variates help only an integrand that is monotone along the
//!   sampled axes, and can lose slightly on one symmetric about the centre
//!   of the box. Stratification helps only while a cell resolves the
//!   integrand: on a discontinuity finer than the cells the variance is
//!   unchanged, and the cost is `strata^dim` cells. Importance sampling is
//!   unbiased for any shift, but the weight variance grows and the effective
//!   sample size collapses as the proposal moves away from the target, and
//!   the proposal must dominate the target in the tails. Importance sampling
//!   here is univariate Gaussian only, with no multivariate or adaptive
//!   proposal, and no variance-reduced rule has a parallel variant.
//!
//! The one-dimensional rules and cubature work on independent partitions.

use std::cell::RefCell;
use std::f64::consts::PI;

use num_complex::Complex64;

use crate::kernels::random::Rng;

pub use crate::kernels::simplex_quadrature::SimplexError;
pub use crate::kernels::simplex_quadrature::integrate_simplex;

/// Result of an integration: value, error estimate and cost.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Integral {
    /// Estimated value of the integral.
    pub value: f64,
    /// Estimated absolute error.
    pub error: f64,
    /// Number of integrand evaluations.
    pub evaluations: usize,
    /// Whether the requested tolerance was reached.
    pub converged: bool,
}

mod endpoint;
#[path = "quadrature/gk.rs"]
mod gk;
mod hp;
mod partition;
mod smolyak;

pub use hp::HpError;
pub use hp::HpReport;
pub use hp::HpSide;
pub use hp::HpStop;
pub use hp::integrate_hp;
pub use hp::integrate_hp_breakpoints;
pub use hp::integrate_hp_breakpoints_par;
pub use hp::integrate_hp_par;
pub use smolyak::SmolyakError;
pub use smolyak::SmolyakReport;
pub use smolyak::SmolyakStop;
pub use smolyak::cubature_smolyak;
pub use smolyak::cubature_smolyak_par;

/// Gauss-Kronrod rule family.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GkRule {
    /// 7-point Gauss, 15-point Kronrod.
    G7K15,
    /// 10-point Gauss, 21-point Kronrod.
    G10K21,
}

/// Failure to start or continue a Gauss–Kronrod partition.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum GkError {
    /// Either interval endpoint is nonfinite.
    InvalidInterval,
    /// An absolute or relative tolerance is negative or nonfinite.
    InvalidTolerance,
    /// Breakpoints are not strictly increasing and strictly inside the interval.
    InvalidBreakpoints,
    /// The initial partition requires more panels than the budget allows.
    PanelBudget,
    /// A panel or aggregate estimate is nonfinite.
    NonFiniteEstimate,
    /// The embedding host cancelled the integration.
    Cancelled,
}

impl std::fmt::Display for GkError {
    fn fmt(
        &self,
        f: &mut std::fmt::Formatter<'_>,
    ) -> std::fmt::Result {
        f.write_str(match self {
            | Self::InvalidInterval => "Gauss–Kronrod endpoints must be finite",
            | Self::InvalidTolerance => "Gauss–Kronrod tolerances must be finite and nonnegative",
            | Self::InvalidBreakpoints => {
                "Gauss–Kronrod breakpoints must be strictly increasing and interior"
            },
            | Self::PanelBudget => "the initial Gauss–Kronrod partition exceeds the panel budget",
            | Self::NonFiniteEstimate => "the Gauss–Kronrod estimate is nonfinite",
            | Self::Cancelled => "Gauss–Kronrod integration was cancelled",
        })
    }
}

impl std::error::Error for GkError {}

/// One Gauss-Kronrod panel on `[a, b]` returning `(kronrod, error, evals)`.
///
/// The error is the QUADPACK heuristic built from the Gauss/Kronrod
/// difference and the integral of `|f - mean|`.
pub fn gk_panel<F: Fn(f64) -> f64>(
    f: &F,
    a: f64,
    b: f64,
    rule: GkRule,
) -> (f64, f64, usize) {
    gk::panel_with(a, b, rule, |nodes, values| {
        for (value, &node) in values.iter_mut().zip(nodes) {
            *value = f(node);
        }
    })
}

/// One complex panel with shared nodes and independent component error estimates.
pub(crate) fn gk_panel_complex(
    a: f64,
    b: f64,
    rule: GkRule,
    evaluate: impl Fn(f64) -> num_complex::Complex64,
) -> (num_complex::Complex64, [f64; 2], usize) {
    let mut imaginary = [0.0; 21];
    let (re, re_error, calls) = gk::panel_with(a, b, rule, |nodes, real| {
        for ((out_real, out_imaginary), &node) in real.iter_mut().zip(&mut imaginary).zip(nodes) {
            let value = evaluate(node);
            *out_real = value.re;
            *out_imaginary = value.im;
        }
    });
    let (im, im_error, _) = gk::panel_with(a, b, rule, |_, values| {
        for (value, sampled) in values.iter_mut().zip(imaginary) {
            *value = sampled;
        }
    });
    (
        num_complex::Complex64::new(re, im),
        [re_error, im_error],
        calls,
    )
}

/// [`gk_panel`] with the `2n - 1` node evaluations done in parallel.
///
/// The panel's arithmetic is identical to the serial rule. Parallel evaluation
/// is most useful when one evaluation of `f` is expensive and the callback is `Sync`.
pub fn gk_panel_par<F: Fn(f64) -> f64 + Sync>(
    f: &F,
    a: f64,
    b: f64,
    rule: GkRule,
) -> (f64, f64, usize) {
    gk::panel_with(a, b, rule, |nodes, values| {
        crate::kernels::par::for_each_mut(values, 2, |index, value| *value = f(nodes[index]));
    })
}

/// Adaptive Gauss-Kronrod integration of `f` over `[a, b]`.
///
/// The interval with the largest error estimate is bisected until the total
/// error is below `max(abs_tol, rel_tol * |value|)` or `max_panels` panels
/// exist. An unconverged refinement may use Wynn extrapolation of recent
/// totals. Cancellation is checked between panels and stops refinement with
/// `converged = false`. The first panel is evaluated even if `max_panels` is zero.
pub fn integrate_gk<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    rule: GkRule,
    abs_tol: f64,
    rel_tol: f64,
    max_panels: usize,
) -> Integral {
    gk::integrate(
        |pa, pb| gk_panel(&f, pa, pb, rule),
        (!crate::kernels::exact_eq(a, b)).then_some((a, b)),
        abs_tol,
        rel_tol,
        max_panels,
    )
    .unwrap_or_else(|(_, estimate)| estimate)
}

/// [`integrate_gk`] with the nodes of each panel evaluated by [`gk_panel_par`].
///
/// For a pure callback the partition, arithmetic and result are bit-identical
/// to the serial driver, regardless of the number of Rayon workers.
pub fn integrate_gk_par<F: Fn(f64) -> f64 + Sync>(
    f: F,
    a: f64,
    b: f64,
    rule: GkRule,
    abs_tol: f64,
    rel_tol: f64,
    max_panels: usize,
) -> Integral {
    gk::integrate(
        |pa, pb| gk_panel_par(&f, pa, pb, rule),
        (!crate::kernels::exact_eq(a, b)).then_some((a, b)),
        abs_tol,
        rel_tol,
        max_panels,
    )
    .unwrap_or_else(|(_, estimate)| estimate)
}

/// Adaptive Gauss–Kronrod integration split at known interior breakpoints.
///
/// Supply breakpoints in increasing coordinate order even for reversed limits.
/// Kronrod samples each subinterval's interior, avoiding the breakpoints for
/// ordinary representable intervals. The panel budget and the tolerance
/// `max(abs_tol, rel_tol * |value|)` apply to the entire partition. Exhausting
/// the refinement budget returns an estimate with `converged = false` if the
/// error is still above tolerance.
///
/// # Errors
/// Returns an error for invalid endpoints, tolerances or breakpoints, an
/// insufficient initial panel budget, a nonfinite estimate, or cancellation.
#[allow(
    clippy::too_many_arguments,
    reason = "solver/kernel signature matches mathematical parameterization"
)] // same explicit controls as [`integrate_gk`] plus breakpoints
pub fn integrate_gk_breakpoints<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    breakpoints: &[f64],
    rule: GkRule,
    abs_tol: f64,
    rel_tol: f64,
    max_panels: usize,
) -> Result<Integral, GkError> {
    if !(a.is_finite() && b.is_finite()) {
        return Err(GkError::InvalidInterval);
    }
    if !abs_tol.is_finite() || !rel_tol.is_finite() || abs_tol < 0.0 || rel_tol < 0.0 {
        return Err(GkError::InvalidTolerance);
    }
    let lo = a.min(b);
    let hi = a.max(b);
    if breakpoints.iter().any(|&x| !(lo < x && x < hi))
        || breakpoints.windows(2).any(|pair| pair[0] >= pair[1])
    {
        return Err(GkError::InvalidBreakpoints);
    }
    let reversed = a > b;
    let count = if crate::kernels::exact_eq(a, b) {
        0
    } else {
        breakpoints.len() + 1
    };
    if count > max_panels {
        return Err(GkError::PanelBudget);
    }
    let panels = (0..count).scan(a, |left, index| {
        let right = if index == breakpoints.len() {
            b
        } else if reversed {
            breakpoints[breakpoints.len() - 1 - index]
        } else {
            breakpoints[index]
        };
        let panel = (*left, right);
        *left = right;
        Some(panel)
    });
    gk::integrate(
        |pa, pb| gk_panel(&f, pa, pb, rule),
        panels,
        abs_tol,
        rel_tol,
        max_panels,
    )
    .map_err(|(error, _)| error)
}

/// Adaptive G7K15 integration with a default panel budget (2000).
/// `tol` is the relative tolerance (absolute is `1e-3 * tol`).
pub fn integrate<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    tol: f64,
) -> Integral {
    integrate_gk(f, a, b, GkRule::G7K15, tol * 1e-3, tol, 2000)
}

/// Integral over `[a, inf)` using `x = a + t/(1-t)`, `t in [0, 1)`.
pub fn integrate_semi_infinite<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    tol: f64,
) -> Integral {
    let g = |t: f64| {
        let s = 1.0 - t;
        if s <= 0.0 {
            return 0.0;
        }
        f(a + t / s) / (s * s)
    };
    integrate_gk(g, 0.0, 1.0, GkRule::G10K21, tol * 1e-3, tol, 2000)
}

/// Integral over `(-inf, inf)` using `x = t/(1-t^2)`, `t in (-1, 1)`.
pub fn integrate_infinite<F: Fn(f64) -> f64>(
    f: F,
    tol: f64,
) -> Integral {
    let g = |t: f64| {
        let s = 1.0 - t * t;
        if s <= 0.0 {
            return 0.0;
        }
        f(t / s) * (1.0 + t * t) / (s * s)
    };
    integrate_gk(g, -1.0, 1.0, GkRule::G10K21, tol * 1e-3, tol, 2000)
}

/// Generic double-exponential driver. The map returns the nodes at `t` and `-t`
/// and their weights for nonnegative `t`.
///
/// Evaluates trapezoid sums with step `2^-level` on `t in [-tmax, tmax]`,
/// reusing earlier levels, until two successive levels agree.
fn de_driver<F: Fn(f64) -> f64, M: Fn(f64) -> [(f64, f64); 2]>(
    f: &F,
    map: &M,
    tmax: f64,
    tol: f64,
    max_level: u32,
    tails: Option<Integral>,
) -> Integral {
    let offset = tails.map_or(0.0, |t| t.value);
    let uncertainty = tails.map_or(0.0, |t| t.error);
    let term = |(x, w): (f64, f64)| {
        if !w.is_finite() || w == 0.0 {
            return 0.0;
        }
        f(x) * w
    };
    let pair = |t| {
        let [positive, negative] = map(t);
        term(positive) + term(negative)
    };
    // t = 0 is one node. Keep the callback order and the pairwise sum
    // used for all later nodes, including when a weight skips evaluation.
    let mut sum = term(map(0.0)[0]);
    let mut evals = 1_usize.saturating_add(tails.map_or(0, |t| t.evaluations));
    let mut h = 1.0;
    let mut k = 1.0;
    while k <= tmax {
        sum += pair(k);
        evals = evals.saturating_add(2);
        k += 1.0;
    }
    if !sum.is_finite() {
        return Integral {
            value: f64::NAN,
            error: f64::INFINITY,
            evaluations: evals,
            converged: false,
        };
    }
    let mut prev = sum * h + offset;
    let mut result = Integral {
        value: prev,
        error: f64::INFINITY,
        evaluations: evals,
        converged: false,
    };
    for _ in 1..=max_level {
        h *= 0.5;
        let mut k = h;
        while k <= tmax {
            sum += pair(k);
            evals = evals.saturating_add(2);
            k += 2.0 * h;
        }
        if !sum.is_finite() {
            return Integral {
                value: f64::NAN,
                error: f64::INFINITY,
                evaluations: evals,
                converged: false,
            };
        }
        let cur = sum * h + offset;
        let delta = (cur - prev).abs();
        let err = delta + uncertainty;
        result = Integral {
            value: cur,
            error: err,
            evaluations: evals,
            converged: err.is_finite()
                && cur.is_finite()
                && (err <= tol * cur.abs() || err <= 1e-15),
        };
        // Finer DE steps cannot reduce the fitted tail uncertainty.
        let target = (tol * cur.abs()).max(1e-15);
        if result.converged || (uncertainty >= target && delta <= target) {
            break;
        }
        prev = cur;
    }
    result
}

/// Tanh-sinh quadrature on `[a, b]`.
///
/// Handles integrable endpoint singularities (`1/sqrt(x)`, `log x`, ...)
/// because the nodes cluster double-exponentially at the end points and the
/// integrand is never evaluated at them. `tol` is the relative tolerance.
/// A geometric stencil detects algebraic and power-logarithmic tails and
/// estimates their integrals analytically. The error includes a holdout
/// discrepancy for the fit and is a heuristic, not a rigorous bound.
pub fn tanh_sinh<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    tol: f64,
) -> Integral {
    tanh_sinh_with_levels(f, a, b, tol, 10)
}

/// Tanh-sinh quadrature with an explicit refinement budget.
///
/// A zero budget returns an unconverged estimate. Refinement is capped at 20
/// levels to keep its exponentially growing node count bounded. Evaluation
/// counts include endpoint probes and the nominal DE nodes, including nodes
/// skipped when they round to an endpoint.
pub fn tanh_sinh_with_levels<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    tol: f64,
    max_levels: usize,
) -> Integral {
    if a > b {
        // An oriented integral: ∫_a^b f = -∫_b^a f.
        let reversed = tanh_sinh_with_levels(f, b, a, tol, max_levels);
        return Integral {
            value: -reversed.value,
            ..reversed
        };
    }
    if !a.is_finite() || !b.is_finite() || !tol.is_finite() || tol <= 0.0 {
        return Integral {
            value: f64::NAN,
            error: f64::INFINITY,
            evaluations: 0,
            converged: false,
        };
    }
    if crate::kernels::exact_eq(a, b) {
        return Integral {
            value: 0.0,
            error: 0.0,
            evaluations: 0,
            converged: true,
        };
    }
    let span = b - a;
    let half = if span.is_finite() {
        0.5 * span
    } else {
        0.5 * b - 0.5 * a
    };
    if a.next_up() >= b {
        return Integral {
            value: f64::NAN,
            error: f64::INFINITY,
            evaluations: 0,
            converged: false,
        };
    }
    let mut probes = 0;
    let (left, right) = if max_levels > 0 {
        (
            endpoint::Tail::estimate(&f, a, b, half, &mut probes),
            endpoint::Tail::estimate(&f, b, a, half, &mut probes),
        )
    } else {
        (endpoint::Tail::default(), endpoint::Tail::default())
    };
    let tails = left.combine(&right, probes);
    if !tails.value.is_finite() {
        return tails;
    }
    let half = half - left.width.midpoint(right.width);
    // For opposite extreme bounds the central Jacobian π half / 2
    // overflows even if the weighted integrand is small.
    let scale = if half > f64::MAX / PI {
        half
    } else {
        1.0
    };
    let scaled = |x| f(x) * scale;
    let map = |t: f64| {
        let u = 0.5 * PI * t.sinh();
        let ch = u.cosh();
        let w = (0.5 * PI * t.cosh() / (ch * ch)) * (half / scale);
        let d = 2.0 / ((2.0 * u.abs()).exp() + 1.0);
        if d <= 0.0 || w == 0.0 {
            return [(a, 0.0); 2];
        }
        let distance = half * d;
        let node = |end: f64, sign: f64, tail: &endpoint::Tail| {
            let ideal = distance + tail.width;
            let x = end + sign * ideal;
            let weight = if x <= a || x >= b {
                0.0
            } else {
                w * tail.transport(ideal, (x - end).abs())
            };
            (x, weight)
        };
        [node(b, -1.0, &right), node(a, 1.0, &left)]
    };
    de_driver(
        &scaled,
        &map,
        6.5,
        tol,
        max_levels.min(20) as u32,
        Some(tails),
    )
}

/// Exp-sinh quadrature on `[a, inf)`; suitable for algebraic or
/// exponential decay and endpoint singularities at `a`.
pub fn exp_sinh<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    tol: f64,
) -> Integral {
    let map = |t: f64| {
        let u = 0.5 * PI * t.sinh();
        let scale = 0.5 * PI * t.cosh();
        // Use separate exponentials to preserve the rounding at each node.
        let node = |u: f64| {
            let e = u.exp();
            (a + e, scale * e)
        };
        [node(u), node(-u)]
    };
    de_driver(&f, &map, 6.5, tol, 10, None)
}

/// Sinh-sinh quadrature on `(-inf, inf)` for rapidly decaying integrands.
pub fn sinh_sinh<F: Fn(f64) -> f64>(
    f: F,
    tol: f64,
) -> Integral {
    let map = |t: f64| {
        let u = 0.5 * PI * t.sinh();
        let x = u.sinh();
        let w = 0.5 * PI * t.cosh() * u.cosh();
        [(x, w), (-x, w)]
    };
    de_driver(&f, &map, 6.5, tol, 10, None)
}

/// Node evaluations below which the parallel rules stay sequential.
const RULE_EVAL_GRAIN: usize = 64;

// Compute the half-width without overflowing for finite endpoints of opposite sign.
fn rule_interval(
    a: f64,
    b: f64,
) -> (f64, f64) {
    let width = b - a;
    let half = if width.is_finite() || !a.is_finite() || !b.is_finite() {
        0.5 * width
    } else {
        0.5 * b - 0.5 * a
    };
    (f64::midpoint(a, b), half)
}

fn evaluate_fixed_rule<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    rule: &(Vec<f64>, Vec<f64>),
) -> f64 {
    let (nodes, weights) = rule;
    let (middle, half) = rule_interval(a, b);
    half * nodes
        .iter()
        .zip(weights)
        .map(|(&node, &weight)| weight * f(middle + half * node))
        .sum::<f64>()
}

fn evaluate_fixed_rule_par<F: Fn(f64) -> f64 + Sync>(
    f: F,
    a: f64,
    b: f64,
    rule: &(Vec<f64>, Vec<f64>),
) -> f64 {
    let (nodes, weights) = rule;
    if !crate::execution::should_split(nodes.len(), RULE_EVAL_GRAIN) {
        return evaluate_fixed_rule(f, a, b, rule);
    }
    let (middle, half) = rule_interval(a, b);
    let mut terms = crate::kernels::reuse::global_pool().scratch_f64(nodes.len());
    crate::kernels::par::map_indexed_into(nodes.len(), RULE_EVAL_GRAIN, &mut terms, |index| {
        weights[index] * f(middle + half * nodes[index])
    });
    half * terms.iter().copied().sum::<f64>()
}

/// Gauss-Legendre nodes and weights on `[-1, 1]` with `n` points
/// (Newton iteration on the Legendre recurrence).
///
/// Orders up to `4096` are cached and reused across calls via
/// [`crate::kernels::reuse::global_pool`].
#[must_use]
pub fn gauss_legendre_rule(n: usize) -> (Vec<f64>, Vec<f64>) {
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let rule = crate::kernels::reuse::global_pool().gauss_legendre_rule(n);
    (rule.0.clone(), rule.1.clone())
}

/// `n`-point Gauss-Legendre quadrature of `f` on `[a, b]`.
pub fn gauss_legendre<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    n: usize,
) -> f64 {
    if n == 0 {
        return 0.0;
    }
    let rule = crate::kernels::reuse::global_pool().gauss_legendre_rule(n);
    evaluate_fixed_rule(f, a, b, &rule)
}

/// [`gauss_legendre`] with the `n` node evaluations spread over the pool.
///
/// The weighted terms are independent and summed in node order, so the value is bit-identical
/// to [`gauss_legendre`] for every thread count. Most useful when one
/// evaluation of `f` is expensive.
pub fn gauss_legendre_par<F: Fn(f64) -> f64 + Sync>(
    f: F,
    a: f64,
    b: f64,
    n: usize,
) -> f64 {
    if n == 0 {
        return 0.0;
    }
    let rule = crate::kernels::reuse::global_pool().gauss_legendre_rule(n);
    evaluate_fixed_rule_par(f, a, b, &rule)
}

/// Clenshaw-Curtis nodes and weights on `[-1, 1]` with `n + 1` points
/// (`n` is rounded up to an even number, at least 2).
///
/// Orders up to `4096` are cached and reused across calls via
/// [`crate::kernels::reuse::global_pool`].
#[must_use]
pub fn clenshaw_curtis_rule(n: usize) -> (Vec<f64>, Vec<f64>) {
    let rule = crate::kernels::reuse::global_pool().clenshaw_curtis_rule(n);
    (rule.0.clone(), rule.1.clone())
}

/// Clenshaw-Curtis quadrature of `f` on `[a, b]` with `n + 1` points.
pub fn clenshaw_curtis<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    n: usize,
) -> f64 {
    let rule = crate::kernels::reuse::global_pool().clenshaw_curtis_rule(n);
    evaluate_fixed_rule(f, a, b, &rule)
}

/// [`clenshaw_curtis`] with the node evaluations spread over the pool.
///
/// Weighted terms are collected in node order and summed
/// in that order, so the value is bit-identical to [`clenshaw_curtis`] for
/// every thread count.
pub fn clenshaw_curtis_par<F: Fn(f64) -> f64 + Sync>(
    f: F,
    a: f64,
    b: f64,
    n: usize,
) -> f64 {
    let rule = crate::kernels::reuse::global_pool().clenshaw_curtis_rule(n);
    evaluate_fixed_rule_par(f, a, b, &rule)
}

/// Romberg integration with Richardson extrapolation of the trapezoid rule.
/// The error is the last difference of diagonal entries.
pub fn romberg<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    tol: f64,
    max_levels: usize,
) -> Integral {
    if !a.is_finite()
        || !b.is_finite()
        || a > b
        || !tol.is_finite()
        || tol <= 0.0
        || !(2..=24).contains(&max_levels)
    {
        return Integral {
            value: f64::NAN,
            error: f64::INFINITY,
            evaluations: 0,
            converged: false,
        };
    }
    if crate::kernels::exact_eq(a, b) {
        return Integral {
            value: 0.0,
            error: 0.0,
            evaluations: 0,
            converged: true,
        };
    }
    let m = max_levels;
    let mut r = vec![vec![0.0; m]; m];
    let mut h = b - a;
    r[0][0] = 0.5 * h * (f(a) + f(b));
    let mut evals = 2;
    let mut err = f64::INFINITY;
    let mut last = 0;
    for i in 1..m {
        h *= 0.5;
        let mut s = 0.0;
        let cnt = 1usize << (i - 1);
        for k in 0..cnt {
            s += f(a + (2 * k + 1) as f64 * h);
        }
        evals += cnt;
        if !s.is_finite() {
            return Integral {
                value: f64::NAN,
                error: f64::INFINITY,
                evaluations: evals,
                converged: false,
            };
        }
        r[i][0] = 0.5 * r[i - 1][0] + h * s;
        for j in 1..=i {
            let p = 4f64.powi(j as i32);
            r[i][j] = (p * r[i][j - 1] - r[i - 1][j - 1]) / (p - 1.0);
        }
        err = (r[i][i] - r[i - 1][i - 1]).abs();
        last = i;
        if err <= tol * r[i][i].abs().max(1e-300) && i >= 3 {
            break;
        }
    }
    let v = r[last][last];
    Integral {
        value: v,
        error: err,
        evaluations: evals,
        converged: err <= tol * v.abs().max(1e-300),
    }
}

/// Filon functional coefficients `(alpha, beta, gamma)` for the half-panel
/// angle `theta = omega * h`.
fn filon_coefficients(theta: f64) -> (f64, f64, f64) {
    if theta.abs() < 0.1 {
        let t2 = theta * theta;
        (
            2.0 * theta.powi(3) / 45.0 - 2.0 * theta.powi(5) / 315.0 + 2.0 * theta.powi(7) / 4725.0,
            2.0 / 3.0 + 2.0 * t2 / 15.0 - 4.0 * t2 * t2 / 105.0 + 2.0 * t2.powi(3) / 567.0,
            4.0 / 3.0 - 2.0 * t2 / 15.0 + t2 * t2 / 210.0 - t2.powi(3) / 11340.0,
        )
    } else {
        let (s, c) = theta.sin_cos();
        let t3 = theta.powi(3);
        (
            (theta * theta + theta * s * c - 2.0 * s * s) / t3,
            2.0 * (theta * (1.0 + c * c) - 2.0 * s * c) / t3,
            4.0 * (s - theta * c) / t3,
        )
    }
}

/// Filon quadrature for `integral_a^b f(x) cos(w x) dx` (`cosine = true`)
/// or `sin(w x)` (`cosine = false`), using `2 * panels` sub-intervals.
///
/// Exact when `f` is quadratic on each double panel, so the accuracy does
/// not degrade as the frequency `w` grows.
pub fn filon<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    omega: f64,
    cosine: bool,
    panels: usize,
) -> f64 {
    let n = panels.max(1);
    let h = (b - a) / (2 * n) as f64;
    let th = omega * h;
    let (alpha, beta, gamma) = filon_coefficients(th);
    let g = |x: f64| {
        if cosine {
            (omega * x).cos()
        } else {
            (omega * x).sin()
        }
    };
    let (fa, fb) = (f(a), f(b));
    let mut even = 0.0;
    let mut odd = 0.0;
    for i in 0..=2 * n {
        let x = a + i as f64 * h;
        let v = f(x) * g(x);
        if i % 2 == 0 {
            let wgt = if i == 0 || i == 2 * n {
                0.5
            } else {
                1.0
            };
            even += wgt * v;
        } else {
            odd += v;
        }
    }
    let boundary = if cosine {
        fb * (omega * b).sin() - fa * (omega * a).sin()
    } else {
        -(fb * (omega * b).cos() - fa * (omega * a).cos())
    };
    h * (alpha * boundary + beta * even + gamma * odd)
}

/// Result of a complex-valued two-dimensional oscillatory quadrature.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct OscillatoryIntegral {
    /// Estimated value of the integral (real and imaginary parts).
    pub value: Complex64,
    /// Estimated absolute error: the Euclidean norm of the complex error.
    pub error: f64,
    /// Number of amplitude evaluations.
    pub evaluations: usize,
    /// Whether the requested tolerance was reached.
    pub converged: bool,
}

/// Largest number of double panels per axis in the adaptive 2-D Filon rules.
const FILON2D_MAX_PANELS: usize = 256;

/// Integrand budget of the general-phase fallback [`oscillatory2d`].
const OSC2D_MAX_EVALS: usize = 200_000;

/// Invalid-result marker of the 2-D oscillatory rules.
const fn invalid_osc2d() -> OscillatoryIntegral {
    OscillatoryIntegral {
        value: Complex64::new(f64::NAN, f64::NAN),
        error: f64::NAN,
        evaluations: 0,
        converged: false,
    }
}

/// Invalid-result marker of [`filon2d`].
const fn invalid_filon2d() -> Integral {
    Integral {
        value: f64::NAN,
        error: f64::NAN,
        evaluations: 0,
        converged: false,
    }
}

/// Whether the box, frequency, phase slopes and tolerance of a 2-D
/// oscillatory rule are usable.
fn osc2d_arguments_valid(
    lo: &[f64],
    hi: &[f64],
    omega: f64,
    phase: &[f64],
    tol: f64,
) -> bool {
    lo.len() == 2
        && hi.len() == 2
        && phase.len() == 2
        && lo.iter().chain(hi).chain(phase).all(|v| v.is_finite())
        && omega.is_finite()
        && tol.is_finite()
        && tol > 0.0
        && hi[0] > lo[0]
        && hi[1] > lo[1]
}

/// Complex moments of the three quadratic Lagrange basis functions on the
/// double panel `[x0, x0 + 2h]`, `integral L_k(x) exp(i omega x) dx`.
///
/// The three entries are the Filon functional applied to the basis: for a
/// quadratic `g` the existing 1-D [`filon`] rule is exactly the linear
/// combination of `g(x0)`, `g(x0 + h)` and `g(x0 + 2h)` with these weights.
fn quadratic_panel_moments(
    x0: f64,
    h: f64,
    omega: f64,
) -> [Complex64; 3] {
    let (alpha, beta, gamma) = filon_coefficients(omega * h);
    let (a, b, c) = (omega * x0, omega * (x0 + h), omega * (x0 + 2.0 * h));
    let half_beta = 0.5 * beta;
    let (sa, ca) = a.sin_cos();
    let (sb, cb) = b.sin_cos();
    let (sc, cc) = c.sin_cos();
    // The cos functional: the endpoint terms also enter the boundary term, the
    // midpoint only through gamma. The sin functional is the same with
    // sin/cos swapped and the sign of the right boundary term flipped.
    let cos = [
        h * (-alpha * sa + half_beta * ca),
        h * gamma * cb,
        h * (alpha * sc + half_beta * cc),
    ];
    let sin = [
        h * (alpha * ca + half_beta * sa),
        h * gamma * sb,
        h * (-alpha * cc + half_beta * sc),
    ];
    [
        Complex64::new(cos[0], sin[0]),
        Complex64::new(cos[1], sin[1]),
        Complex64::new(cos[2], sin[2]),
    ]
}

/// One tensor-product quadratic-Filon sweep over `panels` double panels per
/// axis, for the linear phase `omega * (phase[0] * x + phase[1] * y)`.
///
/// The amplitude is interpolated by the tensor product of the three-point
/// quadratic Lagrange basis on every double panel, and each basis moment is
/// exact for the oscillatory factor. Returns the complex value and the number
/// of amplitude evaluations.
fn filon2d_sweep<F: Fn(f64, f64) -> f64>(
    f: &F,
    lo: &[f64],
    hi: &[f64],
    omega: f64,
    phase: &[f64],
    panels: usize,
) -> (Complex64, usize) {
    let n = panels.max(1);
    let nodes = 2 * n + 1;
    let hx = (hi[0] - lo[0]) / (2 * n) as f64;
    let hy = (hi[1] - lo[1]) / (2 * n) as f64;
    let (wx, wy) = (omega * phase[0], omega * phase[1]);
    let mut mx = Vec::with_capacity(n);
    let mut my = Vec::with_capacity(n);
    for p in 0..n {
        let x0 = lo[0] + 2.0 * p as f64 * hx;
        let y0 = lo[1] + 2.0 * p as f64 * hy;
        mx.push(quadratic_panel_moments(x0, hx, wx));
        my.push(quadratic_panel_moments(y0, hy, wy));
    }
    // The adaptive driver sweeps repeatedly with growing `panels`; keep the
    // (2n + 1)^2 amplitude grid in the shared scratch pool instead of
    // reallocating up to 2 MiB on every sweep.
    let cells = nodes.saturating_mul(nodes);
    let mut grid = crate::kernels::reuse::global_pool().scratch_f64(cells);
    grid.resize(cells, 0.0);
    for i in 0..nodes {
        let x = lo[0] + i as f64 * hx;
        for j in 0..nodes {
            grid[i * nodes + j] = f(x, lo[1] + j as f64 * hy);
        }
    }
    let mut total = Complex64::new(0.0, 0.0);
    for p in 0..n {
        for q in 0..n {
            let mut cell = Complex64::new(0.0, 0.0);
            for a in 0..3 {
                let i = 2 * p + a;
                let mxa = mx[p][a];
                for b in 0..3 {
                    let j = 2 * q + b;
                    cell += grid[i * nodes + j] * mxa * my[q][b];
                }
            }
            total += cell;
        }
    }
    (total, nodes * nodes)
}

/// Adaptive core of the linear-phase 2-D Filon rules.
fn filon2d_adaptive<F: Fn(f64, f64) -> f64>(
    f: &F,
    lo: &[f64],
    hi: &[f64],
    omega: f64,
    phase: &[f64],
    tol: f64,
) -> OscillatoryIntegral {
    let mut panels = 1usize;
    let mut previous: Option<Complex64> = None;
    let mut evaluations = 0usize;
    loop {
        let (value, evals) = filon2d_sweep(f, lo, hi, omega, phase, panels);
        evaluations = evaluations.saturating_add(evals);
        if let Some(coarse) = previous {
            let error = (value - coarse).norm();
            let converged = error <= tol * value.norm().max(1.0);
            if converged || panels >= FILON2D_MAX_PANELS {
                return OscillatoryIntegral {
                    value,
                    error,
                    evaluations,
                    converged,
                };
            }
        }
        previous = Some(value);
        panels *= 2;
    }
}

/// Two-dimensional Filon quadrature of an oscillatory integrand over a box.
///
/// The integrand is `f(x, y) * cos(omega * phi(x, y))` (`cosine = true`) or
/// `f(x, y) * sin(omega * phi(x, y))` (`cosine = false`), for the linear phase
/// `phi(x, y) = a x + b y` with `phase = [a, b]`.
///
/// The amplitude is interpolated by a tensor product of quadratic Lagrange
/// polynomials, one per double panel and axis, and each oscillatory moment is
/// integrated exactly (it is the 1-D [`filon`] functional), so the accuracy
/// does not degrade as `|omega|` grows. The panel count is doubled from one
/// until the difference between successive sweeps is at most
/// `tol * max(|value|, 1)`, so `omega = 0` reproduces the classical Simpson
/// rule (exact for a quadratic amplitude).
///
/// Invalid input (a box dimension list other than two, `hi <= lo`, a
/// non-finite frequency/slope/tolerance, `tol <= 0`) returns `NaN` values
/// with `converged == false`; it never panics.
#[must_use]
pub fn filon2d<F: Fn(f64, f64) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    omega: f64,
    phase: &[f64],
    cosine: bool,
    tol: f64,
) -> Integral {
    if !osc2d_arguments_valid(lo, hi, omega, phase, tol) {
        return invalid_filon2d();
    }
    let complex = filon2d_adaptive(&f, lo, hi, omega, phase, tol);
    Integral {
        value: if cosine {
            complex.value.re
        } else {
            complex.value.im
        },
        error: complex.error,
        evaluations: complex.evaluations,
        converged: complex.converged,
    }
}

/// Two-dimensional complex-exponential Filon quadrature,
/// `integral f(x, y) exp(i omega (a x + b y)) dx dy` over the box `[lo, hi]`,
/// with `phase = [a, b]`.
///
/// Same method and validity rules as [`filon2d`]; the value is returned as a
/// complex number so both the cosine and sine components are available, and
/// the error is the norm of the complex error.
#[must_use]
pub fn filon2d_complex<F: Fn(f64, f64) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    omega: f64,
    phase: &[f64],
    tol: f64,
) -> OscillatoryIntegral {
    if !osc2d_arguments_valid(lo, hi, omega, phase, tol) {
        return invalid_osc2d();
    }
    filon2d_adaptive(&f, lo, hi, omega, phase, tol)
}

/// General-phase fallback for `integral f(x, y) exp(i omega phi(x, y)) dx dy`
/// over the box `[lo, hi]`.
///
/// [`filon2d`] is moment-corrected only for a linear phase. For a nonlinear
/// phase this fallback integrates the real and imaginary oscillating
/// integrands directly with [`cubature_genz_malik`]: deterministic and
/// reliable while the adaptive partition resolves the oscillation, but its
/// cost grows with `|omega|` (there is no frequency-independent 2-D Levin
/// collocation). The tolerance is used as both absolute and relative
/// tolerance of the two cubatures, with an integrand budget of
/// `OSC2D_MAX_EVALS` evaluations per component.
///
/// A non-finite phase at the box corners, edge midpoints or centre, or any
/// other invalid argument, returns `NaN` with `converged == false`.
#[must_use]
pub fn oscillatory2d<F, P>(
    f: F,
    phase: P,
    lo: &[f64],
    hi: &[f64],
    omega: f64,
    tol: f64,
) -> OscillatoryIntegral
where
    F: Fn(f64, f64) -> f64,
    P: Fn(f64, f64) -> f64,
{
    if !osc2d_arguments_valid(lo, hi, omega, &[0.0, 0.0], tol) {
        return invalid_osc2d();
    }
    let (xm, ym) = (lo[0].midpoint(hi[0]), lo[1].midpoint(hi[1]));
    let probes = [
        phase(lo[0], lo[1]),
        phase(hi[0], lo[1]),
        phase(lo[0], hi[1]),
        phase(hi[0], hi[1]),
        phase(xm, ym),
        phase(xm, lo[1]),
        phase(lo[0], ym),
    ];
    if probes.iter().any(|v| !v.is_finite()) {
        return invalid_osc2d();
    }
    let real = cubature_genz_malik(
        |p| {
            let (x, y) = (
                p.first().copied().unwrap_or(0.0),
                p.get(1).copied().unwrap_or(0.0),
            );
            f(x, y) * (omega * phase(x, y)).cos()
        },
        lo,
        hi,
        tol,
        tol,
        OSC2D_MAX_EVALS,
    );
    let imag = cubature_genz_malik(
        |p| {
            let (x, y) = (
                p.first().copied().unwrap_or(0.0),
                p.get(1).copied().unwrap_or(0.0),
            );
            f(x, y) * (omega * phase(x, y)).sin()
        },
        lo,
        hi,
        tol,
        tol,
        OSC2D_MAX_EVALS,
    );
    let value = Complex64::new(real.value, imag.value);
    if !value.re.is_finite() || !value.im.is_finite() {
        return invalid_osc2d();
    }
    OscillatoryIntegral {
        value,
        error: real.error.hypot(imag.error),
        evaluations: real.evaluations.saturating_add(imag.evaluations),
        converged: real.converged && imag.converged,
    }
}

/// Radical inverse of `i` in base `base`.
fn radical_inverse<const BASE: u64>(mut i: u64) -> f64 {
    let inv = 1.0 / BASE as f64;
    let mut f = inv;
    let mut r = 0.0;
    while i > 0 {
        r += (i % BASE) as f64 * f;
        i /= BASE;
        f *= inv;
    }
    r
}

const HALTON_AXES: [fn(u64) -> f64; 16] = [
    radical_inverse::<2>,
    radical_inverse::<3>,
    radical_inverse::<5>,
    radical_inverse::<7>,
    radical_inverse::<11>,
    radical_inverse::<13>,
    radical_inverse::<17>,
    radical_inverse::<19>,
    radical_inverse::<23>,
    radical_inverse::<29>,
    radical_inverse::<31>,
    radical_inverse::<37>,
    radical_inverse::<41>,
    radical_inverse::<43>,
    radical_inverse::<47>,
    radical_inverse::<53>,
];

/// The `index`-th point (`index >= 1`) of the Halton sequence in `dim <= 16` dimensions.
#[must_use]
pub fn halton_point(
    index: u64,
    dim: usize,
) -> Vec<f64> {
    HALTON_AXES
        .iter()
        .take(dim)
        .map(|coordinate| coordinate(index))
        .collect()
}

const SOBOL_DIMENSIONS: usize = 8;
const SOBOL_SCALE: f64 = 1.0 / 4_294_967_296.0;
static SOBOL_DIRECTIONS: [[u32; SOBOL_DIMENSIONS]; u32::BITS as usize] = sobol_directions();

#[allow(
    clippy::single_call_fn,
    reason = "Computes the static direction table at compile time."
)]
const fn sobol_directions() -> [[u32; SOBOL_DIMENSIONS]; u32::BITS as usize] {
    // Degree, coefficients of the primitive polynomial, and initial numerators.
    const PARAMS: [(usize, u32, [u32; 5]); SOBOL_DIMENSIONS - 1] = [
        (1, 0, [1, 0, 0, 0, 0]),
        (2, 1, [1, 3, 0, 0, 0]),
        (3, 1, [1, 3, 1, 0, 0]),
        (3, 2, [1, 1, 1, 0, 0]),
        (4, 1, [1, 1, 3, 3, 0]),
        (4, 4, [1, 3, 5, 13, 0]),
        (5, 2, [1, 1, 5, 5, 17]),
    ];
    let mut directions = [[0; SOBOL_DIMENSIONS]; u32::BITS as usize];
    let mut bit = 0;
    while bit < directions.len() {
        directions[bit][0] = 1 << (31 - bit);
        bit += 1;
    }
    let mut axis = 1;
    while axis < SOBOL_DIMENSIONS {
        let (degree, coefficients, initial) = PARAMS[axis - 1];
        let mut numerators = [0; u32::BITS as usize];
        let mut bit = 0;
        while bit < directions.len() {
            let numerator = if bit < degree {
                initial[bit]
            } else {
                let mut value = numerators[bit - degree] ^ (numerators[bit - degree] << degree);
                let mut k = 1;
                while k < degree {
                    if (coefficients >> (degree - 1 - k)) & 1 == 1 {
                        value ^= numerators[bit - k] << k;
                    }
                    k += 1;
                }
                value
            };
            numerators[bit] = numerator;
            directions[bit][axis] = numerator << (31 - bit);
            bit += 1;
        }
        axis += 1;
    }
    directions
}

/// Generator of the Sobol sequence (up to 8 dimensions, Joe–Kuo directions).
#[derive(Debug, Clone)]
pub struct Sobol {
    dim: usize,
    state: [u32; SOBOL_DIMENSIONS],
    index: u32,
}

impl Sobol {
    /// Creates a generator for `dim` (clamped to 1..=8) dimensions.
    #[must_use]
    pub const fn new(dim: usize) -> Self {
        let dim = if dim == 0 {
            1
        } else if dim > SOBOL_DIMENSIONS {
            SOBOL_DIMENSIONS
        } else {
            dim
        };
        Self {
            dim,
            state: [0; SOBOL_DIMENSIONS],
            index: 0,
        }
    }

    /// Next point in `[0, 1)^dim`, starting at index one. After the last
    /// `u32` index the sequence continues from index zero, the origin.
    pub fn next_point(&mut self) -> Vec<f64> {
        self.advance();
        self.coordinates(&self.state)
    }

    /// Returns the indexed point without changing the sequence's position.
    /// Index zero returns the origin.
    #[must_use]
    pub fn point_at(
        &self,
        index: u32,
    ) -> Vec<f64> {
        self.coordinates(&Self::state_at(index))
    }

    /// Sets the position so that [`Self::next_point`] returns index `index + 1`,
    /// modulo `2^32`. Seeking to zero restarts generation from the first nonzero point.
    pub fn seek(
        &mut self,
        index: u32,
    ) {
        self.state = Self::state_at(index);
        self.index = index;
    }

    fn coordinates(
        &self,
        state: &[u32; SOBOL_DIMENSIONS],
    ) -> Vec<f64> {
        state
            .iter()
            .take(self.dim)
            .map(|&x| f64::from(x) * SOBOL_SCALE)
            .collect()
    }

    fn state_at(index: u32) -> [u32; SOBOL_DIMENSIONS] {
        let mut gray = index ^ (index >> 1);
        let mut state = [0; SOBOL_DIMENSIONS];
        while gray != 0 {
            let direction = &SOBOL_DIRECTIONS[gray.trailing_zeros() as usize];
            for (value, &bit) in state.iter_mut().zip(direction) {
                *value ^= bit;
            }
            gray &= gray - 1;
        }
        state
    }

    fn advance(&mut self) {
        let changed = self.index.trailing_ones() as usize;
        self.index = self.index.wrapping_add(1);
        if let Some(direction) = SOBOL_DIRECTIONS.get(changed) {
            for (value, &bit) in self.state.iter_mut().zip(direction) {
                *value ^= bit;
            }
        } else {
            self.state = [0; SOBOL_DIMENSIONS];
        }
    }
}

/// Low-discrepancy sequence selector for [`quasi_monte_carlo`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LowDiscrepancy {
    /// Halton sequence (dimension up to 16).
    Halton,
    /// Sobol sequence (dimension up to 8).
    Sobol,
}

#[derive(Clone, Copy)]
struct SampleAxis {
    low: f64,
    width: f64,
}

struct QmcBox {
    axes: [SampleAxis; HALTON_AXES.len()],
    dimension: usize,
    volume: f64,
}

impl QmcBox {
    fn new(
        lo: &[f64],
        hi: &[f64],
        n: usize,
        sequence: LowDiscrepancy,
    ) -> Option<Self> {
        let max_dimension = match sequence {
            | LowDiscrepancy::Halton => HALTON_AXES.len(),
            | LowDiscrepancy::Sobol => SOBOL_DIMENSIONS,
        };
        if n == 0 || lo.len() != hi.len() || lo.len() > max_dimension {
            return None;
        }
        let mut axes = [SampleAxis { low: 0.0, width: 0.0 }; HALTON_AXES.len()];
        let mut volume = 1.0;
        for ((&low, &high), axis) in lo.iter().zip(hi).zip(&mut axes) {
            let width = high - low;
            if !width.is_finite() {
                return None;
            }
            *axis = SampleAxis { low, width };
            volume *= width;
        }
        Some(Self {
            axes,
            dimension: lo.len(),
            volume,
        })
    }

    #[inline]
    fn sample(
        &self,
        sequence: LowDiscrepancy,
        index: usize,
        sobol: &mut Sobol,
        point: &mut [f64],
    ) {
        let samples = point.iter_mut().zip(&self.axes);
        match sequence {
            | LowDiscrepancy::Halton => {
                for ((sample, axis), coordinate) in samples.zip(HALTON_AXES) {
                    *sample = axis.low + axis.width * coordinate(index as u64);
                }
            },
            | LowDiscrepancy::Sobol => {
                sobol.advance();
                for ((sample, axis), state) in samples.zip(sobol.state) {
                    *sample = axis.low + axis.width * (f64::from(state) * SOBOL_SCALE);
                }
            },
        }
    }
}

const UNDEFINED_QMC: Integral = Integral {
    value: f64::NAN,
    error: f64::NAN,
    evaluations: 0,
    converged: false,
};

/// Quasi-Monte Carlo integral of `f` over the box `[lo, hi]`.
///
/// The error estimate is the difference to the estimate that uses only the
/// first half of the points. Matching bounds may describe a reversed axis.
/// Returns an undefined integral without evaluating `f` for mismatched bounds,
/// non-finite axis widths, unsupported dimensions, or a zero sample count.
pub fn quasi_monte_carlo<F: Fn(&[f64]) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    n: usize,
    seq: LowDiscrepancy,
) -> Integral {
    let Some(domain) = QmcBox::new(lo, hi, n, seq) else {
        return UNDEFINED_QMC;
    };
    let mut sobol = Sobol::new(domain.dimension);
    let mut sum = 0.0;
    let mut half = 0.0;
    let mut samples = [0.0; HALTON_AXES.len()];
    let point = &mut samples[..domain.dimension];
    for i in 1..=n {
        domain.sample(seq, i, &mut sobol, point);
        sum += f(point);
        if i == n / 2 {
            half = sum;
        }
    }
    qmc_result(domain.volume, n, sum, half)
}

fn qmc_result(
    volume: f64,
    n: usize,
    sum: f64,
    half: f64,
) -> Integral {
    let value = volume * sum / n as f64;
    let first_half = volume * half / (n / 2).max(1) as f64;
    Integral {
        value,
        error: (value - first_half).abs(),
        evaluations: n,
        converged: true,
    }
}

/// Plain Monte Carlo integral over `[lo, hi]` with a seeded generator;
/// the error is the standard error of the mean.
pub fn monte_carlo<F: Fn(&[f64]) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    n: usize,
    seed: u64,
) -> Integral {
    let dim = lo.len();
    let vol: f64 = lo.iter().zip(hi).map(|(a, b)| b - a).product();
    let mut rng = Rng::new(seed);
    let mut x = vec![0.0; dim];
    let (mut s, mut s2) = (0.0, 0.0);
    for _ in 0..n {
        for d in 0..dim {
            x[d] = lo[d] + (hi[d] - lo[d]) * rng.uniform();
        }
        let v = f(&x);
        s += v;
        s2 += v * v;
    }
    let nf = n as f64;
    let mean = s / nf;
    let var = (s2 / nf - mean.powi(2)).max(0.0);
    Integral {
        value: vol * mean,
        error: vol * (var / nf).sqrt(),
        evaluations: n,
        converged: true,
    }
}

/// Antithetic-variate Monte Carlo integral over `[lo, hi]`.
///
/// Each of the `pairs` iterations draws one uniform point `u` and evaluates
/// the integrand at both `u` and its reflection `1 - u` in every axis; the
/// estimator is the mean of the `pairs` pair averages, so it costs
/// `2 * pairs` evaluations. Both points are marginally uniform, hence the
/// estimator is unbiased whatever the correlation between them. For an
/// integrand that is monotone along the sampled axes the two evaluations are
/// negatively correlated and the variance is below that of
/// [`monte_carlo`] with the same number of evaluations; for an integrand
/// that is symmetric about the centre of the box the correlation is positive
/// and the variance can be slightly worse.
///
/// The reported error is the standard error of the pair averages, which is
/// the correct standard error of this estimator and already accounts for the
/// correlation.
#[must_use]
pub fn monte_carlo_antithetic<F: Fn(&[f64]) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    pairs: usize,
    seed: u64,
) -> Integral {
    let dim = lo.len();
    let vol: f64 = lo.iter().zip(hi).map(|(a, b)| b - a).product();
    let mut rng = Rng::new(seed);
    let mut x = Vec::with_capacity(dim);
    let mut y = Vec::with_capacity(dim);
    let (mut s, mut s2) = (0.0, 0.0);
    for _ in 0..pairs {
        x.clear();
        y.clear();
        for (&a, &b) in lo.iter().zip(hi) {
            let u = rng.uniform();
            x.push(a + (b - a) * u);
            y.push(a + (b - a) * (1.0 - u));
        }
        let g = f64::midpoint(f(&x), f(&y));
        s += g;
        s2 += g * g;
    }
    let nf = pairs as f64;
    let mean = s / nf;
    let mean_sq = mean * mean;
    let var = (s2 / nf - mean_sq).max(0.0);
    Integral {
        value: vol * mean,
        error: vol * (var / nf).sqrt(),
        evaluations: pairs.saturating_mul(2),
        converged: true,
    }
}

/// Stratified Monte Carlo integral over `[lo, hi]`.
///
/// Every axis is cut into `strata_per_axis` equal cells, so the box has
/// `strata_per_axis^dim` strata and each stratum receives `per_stratum`
/// uniform samples. The estimator is the volume-weighted sum of the stratum
/// means and the error is the root of the sum of the squared stratum
/// standard errors, which is unbiased and never assumes that the strata are
/// equally variable.
///
/// Stratification removes the between-stratum part of the variance, so it
/// pays when the integrand is smooth on the scale of a cell (the within-cell
/// variance falls like the square of the cell width) and buys nothing when
/// the integrand varies inside every cell, as a discontinuity finer than the
/// grid does. The cost is exponential in the dimension: `strata^dim *
/// per_stratum` evaluations. Arguments below one are treated as one.
///
/// Returns `converged = false` with a `NaN` value and no evaluations when
/// `strata_per_axis^dim * per_stratum` does not fit in a `usize`.
#[must_use]
pub fn monte_carlo_stratified<F: Fn(&[f64]) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    strata_per_axis: usize,
    per_stratum: usize,
    seed: u64,
) -> Integral {
    let dim = lo.len();
    let k = strata_per_axis.max(1);
    let m = per_stratum.max(1);
    let degenerate = Integral {
        value: f64::NAN,
        error: f64::INFINITY,
        evaluations: 0,
        converged: false,
    };
    let Some(total) = k.checked_pow(dim as u32) else {
        return degenerate;
    };
    let Some(evals) = total.checked_mul(m) else {
        return degenerate;
    };
    let vol: f64 = lo.iter().zip(hi).map(|(a, b)| b - a).product();
    let cell_vol = vol / total as f64;
    let kf = k as f64;
    let mut rng = Rng::new(seed);
    let mut cell = vec![0usize; dim];
    let mut x = Vec::with_capacity(dim);
    let (mut value, mut variance) = (0.0, 0.0);
    for s in 0..total {
        let mut rest = s;
        for slot in cell.iter_mut().rev() {
            *slot = rest % k;
            rest /= k;
        }
        let (mut sum, mut sum2) = (0.0, 0.0);
        for _ in 0..m {
            x.clear();
            for ((&a, &b), &i) in lo.iter().zip(hi).zip(cell.iter()) {
                let h = (b - a) / kf;
                x.push(a + (i as f64 + rng.uniform()) * h);
            }
            let v = f(&x);
            sum += v;
            sum2 += v * v;
        }
        let mf = m as f64;
        let mean = sum / mf;
        let mean_sq = mean * mean;
        let var = (sum2 / mf - mean_sq).max(0.0);
        value += cell_vol * mean;
        variance += cell_vol * cell_vol * var / mf;
    }
    Integral {
        value,
        error: variance.sqrt(),
        evaluations: evals,
        converged: true,
    }
}

/// Normalised univariate Gaussian density `N(mean, sd^2)`, used as the target
/// or the proposal of [`importance_sampling_gaussian`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Gaussian {
    /// Mean of the distribution.
    pub mean: f64,
    /// Standard deviation. It must be positive; it is not checked, and a
    /// non-positive value makes [`Gaussian::pdf`] return a non-finite number.
    pub sd: f64,
}

impl Gaussian {
    /// Creates a Gaussian with the given mean and standard deviation.
    #[must_use]
    pub const fn new(
        mean: f64,
        sd: f64,
    ) -> Self {
        Self { mean, sd }
    }

    /// Density at `x`.
    #[must_use]
    pub fn pdf(
        self,
        x: f64,
    ) -> f64 {
        let z = (x - self.mean) / self.sd;
        (-0.5 * z * z).exp() / (self.sd * (2.0 * PI).sqrt())
    }

    /// Draws one sample with `rng`.
    pub fn sample(
        self,
        rng: &mut Rng,
    ) -> f64 {
        self.mean + self.sd * rng.normal()
    }

    /// Importance weight `target(x) / proposal(x)` of a point `x` drawn from
    /// `proposal` when `self` is the target density.
    ///
    /// The weight has mean one under the proposal whenever the proposal has
    /// the same support, which is what makes the estimator of
    /// [`importance_sampling_gaussian`] unbiased.
    #[must_use]
    pub fn weight(
        self,
        proposal: Self,
        x: f64,
    ) -> f64 {
        self.pdf(x) / proposal.pdf(x)
    }
}

/// Importance-sampling estimate and the effective sample size of its weights.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ImportanceSample {
    /// Weighted estimate of `∫ f dP_target` and its standard error.
    pub integral: Integral,
    /// Effective sample size `(Σ w)^2 / Σ w^2` of the weights, between 1 and
    /// the number of draws. It falls as the proposal moves away from the
    /// target and is the honest diagnostic of how much of the sample the
    /// estimate actually uses.
    pub ess: f64,
}

/// Importance-sampling estimate of `∫ f(x) p_target(x) dx`.
///
/// Draws `n` points from `proposal` and averages `f(x) * p_target(x) /
/// p_proposal(x)`. Because the weight has mean one under the proposal, the
/// estimator is unbiased for the target integral whatever the shift; what
/// the shift costs is variance, visible in the effective sample size. The
/// proposal must be non-degenerate and have at least the support of the
/// target, otherwise the weights are not finite and the estimate is not
/// defined.
///
/// The error is the sample standard error of the weighted terms, and the
/// effective sample size is `(Σ w)^2 / Σ w^2`.
#[must_use]
pub fn importance_sampling_gaussian<F: Fn(f64) -> f64>(
    f: F,
    target: Gaussian,
    proposal: Gaussian,
    n: usize,
    seed: u64,
) -> ImportanceSample {
    let mut rng = Rng::new(seed);
    let (mut sum_w, mut sum_w2) = (0.0, 0.0);
    let (mut sum_g, mut sum_g2) = (0.0, 0.0);
    for _ in 0..n {
        let x = proposal.sample(&mut rng);
        let w = target.weight(proposal, x);
        let g = f(x) * w;
        sum_w += w;
        sum_w2 += w * w;
        sum_g += g;
        sum_g2 += g * g;
    }
    let nf = n as f64;
    let mean = sum_g / nf;
    let mean_sq = mean * mean;
    let var = (sum_g2 / nf - mean_sq).max(0.0);
    let ess = if sum_w2 > 0.0 {
        sum_w * sum_w / sum_w2
    } else {
        0.0
    };
    ImportanceSample {
        integral: Integral {
            value: mean,
            error: (var / nf).sqrt(),
            evaluations: n,
            converged: true,
        },
        ess,
    }
}

/// Nested adaptive Gauss-Kronrod cubature over the box `[lo, hi]`
/// (practical up to about four dimensions).
pub fn cubature_nested<F: Fn(&[f64]) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    tol: f64,
) -> Integral {
    fn rec<F: Fn(&[f64]) -> f64>(
        f: &F,
        lo: &[f64],
        hi: &[f64],
        level: usize,
        point: &RefCell<Vec<f64>>,
        count: &RefCell<usize>,
        tol: f64,
    ) -> f64 {
        if level == lo.len() {
            *count.borrow_mut() += 1;
            return f(&point.borrow());
        }
        let g = |x: f64| {
            point.borrow_mut()[level] = x;
            rec(f, lo, hi, level + 1, point, count, tol)
        };
        integrate_gk(g, lo[level], hi[level], GkRule::G7K15, tol * 1e-2, tol, 200).value
    }
    let point = RefCell::new(vec![0.0; lo.len()]);
    let count = RefCell::new(0usize);
    let value = rec(&f, lo, hi, 0, &point, &count, tol);
    let e = *count.borrow();
    Integral {
        value,
        error: tol * value.abs(),
        evaluations: e,
        converged: true,
    }
}

/// Number of points per block of the parallel Monte Carlo integrators.
const MC_BLOCK: usize = 4096;

/// Parallel [`quasi_monte_carlo`] with a fixed summation order.
///
/// Each block starts at its exact sequence index and then advances locally.
/// Blocks of 4096 points are summed concurrently, and their sums are added
/// in block order. Different thread counts give the same result. The serial
/// implementation adds the same samples with a different association.
pub fn quasi_monte_carlo_par<F: Fn(&[f64]) -> f64 + Sync>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    n: usize,
    seq: LowDiscrepancy,
) -> Integral {
    let Some(domain) = QmcBox::new(lo, hi, n, seq) else {
        return UNDEFINED_QMC;
    };
    let blocks = n.div_ceil(MC_BLOCK);
    let half_n = n / 2;
    // Per block: sum of all points and sum of the points through `half_n`.
    let parts = super::par::map_indexed(blocks, 2, |block| {
        let start = block * MC_BLOCK;
        let end = start.saturating_add(MC_BLOCK).min(n);
        let mut sobol = Sobol::new(domain.dimension);
        if seq == LowDiscrepancy::Sobol {
            sobol.seek(start as u32);
        }
        let mut samples = [0.0; HALTON_AXES.len()];
        let point = &mut samples[..domain.dimension];
        let (mut sum, mut half) = (0.0, 0.0);
        for index in start..end {
            domain.sample(seq, index + 1, &mut sobol, point);
            let value = f(point);
            sum += value;
            if index < half_n {
                half += value;
            }
        }
        (sum, half)
    });
    let (mut sum, mut half) = (0.0, 0.0);
    for (block_sum, block_half) in parts {
        sum += block_sum;
        half += block_half;
    }
    qmc_result(domain.volume, n, sum, half)
}

/// Parallel [`monte_carlo`]: every block of 4096 samples has its own generator stream (seeded from
/// `seed` and the block index), the block sums are combined in block order.
///
/// Deterministic for a given `seed` and `n` whatever the thread count; the samples differ from the
/// serial single-stream function.
pub fn monte_carlo_par<F: Fn(&[f64]) -> f64 + Sync>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    n: usize,
    seed: u64,
) -> Integral {
    let dim = lo.len();
    let vol: f64 = lo.iter().zip(hi).map(|(a, b)| b - a).product();
    let blocks = n.div_ceil(MC_BLOCK);
    let parts: Vec<(f64, f64)> = super::par::map_indexed(blocks, 2, |b| {
        let mut rng = Rng::new(seed ^ (b as u64 + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
        let count = MC_BLOCK.min(n - b * MC_BLOCK);
        let mut x = vec![0.0; dim];
        let (mut s, mut s2) = (0.0, 0.0);
        for _ in 0..count {
            for d in 0..dim {
                x[d] = lo[d] + (hi[d] - lo[d]) * rng.uniform();
            }
            let v = f(&x);
            s += v;
            s2 += v * v;
        }
        (s, s2)
    });
    let (mut s, mut s2) = (0.0, 0.0);
    for (a, b) in parts {
        s += a;
        s2 += b;
    }
    let nf = n as f64;
    let mean = s / nf;
    let var = (s2 / nf - mean.powi(2)).max(0.0);
    Integral {
        value: vol * mean,
        error: vol * (var / nf).sqrt(),
        evaluations: n,
        converged: true,
    }
}

/// Parallel [`cubature_nested`]: the 15 nodes of every outer panel are inner integrals evaluated
/// concurrently ([`integrate_gk_par`]); each node owns its inner state.
///
/// Value and evaluation count are identical to the serial function.
pub fn cubature_nested_par<F: Fn(&[f64]) -> f64 + Sync>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    tol: f64,
) -> Integral {
    if lo.is_empty() {
        let v = f(&[]);
        return Integral {
            value: v,
            error: tol * v.abs(),
            evaluations: 1,
            converged: true,
        };
    }
    let count = std::sync::atomic::AtomicUsize::new(0);
    let outer = |x: f64| {
        let mut point = vec![0.0; lo.len()];
        point[0] = x;
        cubature_nested_tail(&f, lo, hi, 1, &mut point, tol, &count)
    };
    let value = integrate_gk_par(outer, lo[0], hi[0], GkRule::G7K15, tol * 1e-2, tol, 200).value;
    let e = count.load(std::sync::atomic::Ordering::Relaxed);
    Integral {
        value,
        error: tol * value.abs(),
        evaluations: e,
        converged: true,
    }
}

fn cubature_nested_tail<F: Fn(&[f64]) -> f64>(
    f: &F,
    lo: &[f64],
    hi: &[f64],
    level: usize,
    point: &mut Vec<f64>,
    tol: f64,
    count: &std::sync::atomic::AtomicUsize,
) -> f64 {
    if level == lo.len() {
        count.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        return f(point);
    }
    let cell = RefCell::new(std::mem::take(point));
    let g = |x: f64| {
        cell.borrow_mut()[level] = x;
        let mut p = cell.borrow().clone();
        cubature_nested_tail(f, lo, hi, level + 1, &mut p, tol, count)
    };
    let v = integrate_gk(g, lo[level], hi[level], GkRule::G7K15, tol * 1e-2, tol, 200).value;
    *point = cell.into_inner();
    v
}

/// A region of the Genz-Malik adaptive cubature.
#[derive(Debug)]
struct GmRegion {
    center: Vec<f64>,
    half: Vec<f64>,
    value: f64,
    error: f64,
    axis: usize,
}

impl PartialEq for GmRegion {
    fn eq(
        &self,
        other: &Self,
    ) -> bool {
        self.error == other.error
    }
}
impl Eq for GmRegion {}
impl PartialOrd for GmRegion {
    fn partial_cmp(
        &self,
        other: &Self,
    ) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for GmRegion {
    fn cmp(
        &self,
        other: &Self,
    ) -> std::cmp::Ordering {
        self.error
            .partial_cmp(&other.error)
            .unwrap_or(std::cmp::Ordering::Equal)
    }
}

/// Applies the embedded Genz-Malik degree-7/5 rule on one region and
/// returns the region with its value, error estimate and split axis.
fn gm_apply<F: Fn(&[f64]) -> f64>(
    f: &F,
    center: Vec<f64>,
    half: Vec<f64>,
) -> GmRegion {
    let n = center.len();
    let nf = n as f64;
    let l2 = (9.0_f64 / 70.0).sqrt();
    let l4 = (9.0_f64 / 10.0).sqrt();
    let l5 = (9.0_f64 / 19.0).sqrt();
    let w1 = (12824.0 - 9120.0 * nf + 400.0 * nf * nf) / 19683.0;
    let w2 = 980.0 / 6561.0;
    let w3 = (1820.0 - 400.0 * nf) / 19683.0;
    let w4 = 200.0 / 19683.0;
    let w5 = 6859.0 / 19683.0 / 2.0_f64.powi(n as i32);
    let e1 = (729.0 - 950.0 * nf + 50.0 * nf * nf) / 729.0;
    let e2 = 245.0 / 486.0;
    let e3 = (265.0 - 100.0 * nf) / 1458.0;
    let e4 = 25.0 / 729.0;
    let mut p = center.clone();
    let f0 = f(&p);
    let mut s2 = vec![0.0; n];
    let mut s3 = vec![0.0; n];
    for i in 0..n {
        let c = center[i];
        p[i] = c + l2 * half[i];
        let a = f(&p);
        p[i] = c - l2 * half[i];
        s2[i] = a + f(&p);
        p[i] = c + l4 * half[i];
        let a = f(&p);
        p[i] = c - l4 * half[i];
        s3[i] = a + f(&p);
        p[i] = c;
    }
    let mut s4 = 0.0;
    for i in 0..n {
        for j in i + 1..n {
            for (si, sj) in [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)] {
                p[i] = center[i] + si * l4 * half[i];
                p[j] = center[j] + sj * l4 * half[j];
                s4 += f(&p);
            }
            p[i] = center[i];
            p[j] = center[j];
        }
    }
    let mut s5 = 0.0;
    for mask in 0..(1usize << n) {
        for i in 0..n {
            let sgn = if (mask >> i) & 1 == 1 {
                1.0
            } else {
                -1.0
            };
            p[i] = center[i] + sgn * l5 * half[i];
        }
        s5 += f(&p);
    }
    let vol: f64 = half.iter().map(|h| 2.0 * h).product();
    let t2: f64 = s2.iter().sum();
    let t3: f64 = s3.iter().sum();
    let i7 = vol * (w1 * f0 + w2 * t2 + w3 * t3 + w4 * s4 + w5 * s5);
    let i5 = vol * (e1 * f0 + e2 * t2 + e3 * t3 + e4 * s4);
    let ratio = (l4 * l4) / (l2 * l2);
    let mut axis = 0;
    let mut best = -1.0;
    for i in 0..n {
        let d = (s3[i] - 2.0 * f0 - ratio * (s2[i] - 2.0 * f0)).abs();
        if d > best * (1.0 + 1e-12) || (d >= best * (1.0 - 1e-12) && half[i] > half[axis]) {
            best = d;
            axis = i;
        }
    }
    GmRegion {
        center,
        half,
        value: i7,
        error: (i7 - i5).abs(),
        axis,
    }
}

/// Number of integrand evaluations per Genz-Malik rule application.
const fn gm_cost(n: usize) -> usize {
    1 + 4 * n + 2 * n * (n - 1) + (1usize << n)
}

/// Adaptive Genz-Malik cubature over the box `[lo, hi]`.
///
/// Each region is integrated with the degree-7 Genz-Malik rule
/// (`1 + 4n + 2n(n-1) + 2^n` points) whose embedded degree-5 rule gives
/// the error estimate; the region with the largest error is bisected
/// along the axis with the largest fourth divided difference. The box
/// is first split uniformly into a few sub-boxes so that narrow peaks
/// are not missed. Stops when the total error is below
/// `max(abs_tol, rel_tol * |value|)` or after `max_evals` integrand
/// evaluations (`converged == false`). Intended for 2 to about 8
/// dimensions.
///
/// A bisection only replaces a region by its two halves, so the regions
/// always tile the box exactly: their volumes sum to the box volume and no
/// two overlap. `value` and `error` are the sums of the region values and
/// of the region estimates; the estimate is the embedded degree-5/7
/// difference, a heuristic rather than a rigorous bound (see the module
/// limitations).
pub fn cubature_genz_malik<F: Fn(&[f64]) -> f64>(
    f: F,
    lo: &[f64],
    hi: &[f64],
    abs_tol: f64,
    rel_tol: f64,
    max_evals: usize,
) -> Integral {
    gm_adaptive(&f, lo, hi, abs_tol, rel_tol, max_evals).0
}

/// The adaptive loop of [`cubature_genz_malik`], also returning the final
/// partition so that the tiling invariants can be checked in the tests.
fn gm_adaptive<F: Fn(&[f64]) -> f64>(
    f: &F,
    lo: &[f64],
    hi: &[f64],
    abs_tol: f64,
    rel_tol: f64,
    max_evals: usize,
) -> (Integral, Vec<GmRegion>) {
    let n = lo.len();
    if n == 0 || hi.len() != n || n > 20 {
        return (
            Integral {
                value: f64::NAN,
                error: f64::NAN,
                evaluations: 0,
                converged: false,
            },
            Vec::new(),
        );
    }
    let cost = gm_cost(n);
    // Initial uniform split. `2^n` corners per region make the grid cost
    // exponential, so shrink it when the budget cannot cover it.
    let mut parts = ((64.0_f64).powf(1.0 / n as f64).floor() as usize).max(2);
    while parts > 2 && parts.pow(n as u32).saturating_mul(cost) > max_evals {
        parts -= 1;
    }
    let count = parts.pow(n as u32);
    if count.saturating_mul(cost) > max_evals {
        return (
            Integral {
                value: f64::NAN,
                error: f64::NAN,
                evaluations: 0,
                converged: false,
            },
            Vec::new(),
        );
    }
    let mut evals = 0usize;
    let mut value = 0.0;
    let mut error = 0.0;
    let mut heap = std::collections::BinaryHeap::with_capacity(count);
    for idx0 in 0..count {
        let mut idx = idx0;
        let mut center = Vec::with_capacity(n);
        let mut half = Vec::with_capacity(n);
        for (&a, &b) in lo.iter().zip(hi) {
            let k = idx % parts;
            idx /= parts;
            let w = (b - a) / parts as f64;
            center.push(a + w * (k as f64 + 0.5));
            half.push(0.5 * w);
        }
        let region = gm_apply(f, center, half);
        value += region.value;
        error += region.error;
        heap.push(region);
        evals += cost;
    }
    loop {
        let target = abs_tol.max(rel_tol * value.abs());
        if error <= target {
            return (
                Integral {
                    value,
                    error,
                    evaluations: evals,
                    converged: true,
                },
                heap.into_vec(),
            );
        }
        if evals.saturating_add(2 * cost) > max_evals || !value.is_finite() {
            return (
                Integral {
                    value,
                    error,
                    evaluations: evals,
                    converged: false,
                },
                heap.into_vec(),
            );
        }
        let Some(region) = heap.pop() else {
            return (
                Integral {
                    value,
                    error,
                    evaluations: evals,
                    converged: false,
                },
                heap.into_vec(),
            );
        };
        let axis = region.axis;
        let half = region
            .half
            .iter()
            .enumerate()
            .map(|(i, &v)| if i == axis { 0.5 * v } else { v })
            .collect::<Vec<_>>();
        let shift = half.get(axis).copied().unwrap_or(0.0);
        let lower = region
            .center
            .iter()
            .enumerate()
            .map(|(i, &v)| if i == axis { v - shift } else { v })
            .collect::<Vec<_>>();
        let upper = region
            .center
            .iter()
            .enumerate()
            .map(|(i, &v)| if i == axis { v + shift } else { v })
            .collect::<Vec<_>>();
        let first = gm_apply(f, lower, half.clone());
        let second = gm_apply(f, upper, half);
        value += first.value + second.value - region.value;
        error += first.error + second.error - region.error;
        heap.push(first);
        heap.push(second);
        evals += 2 * cost;
    }
}

// ---------------------------------------------------------------------------
// Adaptive quadrature on a triangle
// ---------------------------------------------------------------------------

/// The seven-point Dunavant rule of degree five on a triangle, as barycentric
/// coordinates `(u, v, w)` with `u + v + w = 1`. The weights sum to one, so the
/// rule applied to a triangle of area `A` is `A * sum_i weight_i f(P_i)`.
const DUNANT5: [([f64; 3], f64); 7] = [
    ([1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0], 0.225),
    (
        [
            0.059_715_871_789_769_81,
            0.470_142_064_105_115_05,
            0.470_142_064_105_115_05,
        ],
        0.132_394_152_788_506_16,
    ),
    (
        [
            0.470_142_064_105_115_05,
            0.059_715_871_789_769_81,
            0.470_142_064_105_115_05,
        ],
        0.132_394_152_788_506_16,
    ),
    (
        [
            0.470_142_064_105_115_05,
            0.470_142_064_105_115_05,
            0.059_715_871_789_769_81,
        ],
        0.132_394_152_788_506_16,
    ),
    (
        [
            0.797_426_985_353_087_2,
            0.101_286_507_323_456_33,
            0.101_286_507_323_456_33,
        ],
        0.125_939_180_544_827_13,
    ),
    (
        [
            0.101_286_507_323_456_33,
            0.797_426_985_353_087_2,
            0.101_286_507_323_456_33,
        ],
        0.125_939_180_544_827_13,
    ),
    (
        [
            0.101_286_507_323_456_33,
            0.101_286_507_323_456_33,
            0.797_426_985_353_087_2,
        ],
        0.125_939_180_544_827_13,
    ),
];

/// The three-point midpoint rule of degree two (the edge midpoints, weight
/// `1/3` each), used as the embedded estimate of the degree-five rule.
const MIDPOINT3: [([f64; 3], f64); 3] = [
    ([0.5, 0.5, 0.0], 1.0 / 3.0),
    ([0.5, 0.0, 0.5], 1.0 / 3.0),
    ([0.0, 0.5, 0.5], 1.0 / 3.0),
];

/// The point of the affine triangle with barycentric `weights`.
fn barycentric_point(
    vertices: &[[f64; 2]; 3],
    weights: [f64; 3],
) -> [f64; 2] {
    let [[ax, ay], [bx, by], [cx, cy]] = *vertices;
    [
        weights[0] * ax + weights[1] * bx + weights[2] * cx,
        weights[0] * ay + weights[1] * by + weights[2] * cy,
    ]
}

/// Area of the triangle with the given vertices.
fn triangle_area(vertices: &[[f64; 2]; 3]) -> f64 {
    let [[ax, ay], [bx, by], [cx, cy]] = *vertices;
    0.5 * ((bx - ax) * (cy - ay) - (by - ay) * (cx - ax)).abs()
}

/// The degree-five value and the embedded degree-two error estimate of one
/// triangle.
fn triangle_panel<F: Fn(f64, f64) -> f64>(
    f: &F,
    vertices: &[[f64; 2]; 3],
) -> (f64, f64) {
    let area = triangle_area(vertices);
    let mut fine = 0.0;
    for (weights, weight) in DUNANT5 {
        let [x, y] = barycentric_point(vertices, weights);
        fine += weight * f(x, y);
    }
    let mut coarse = 0.0;
    for (weights, weight) in MIDPOINT3 {
        let [x, y] = barycentric_point(vertices, weights);
        coarse += weight * f(x, y);
    }
    let fine = fine * area;
    let coarse = coarse * area;
    (fine, (fine - coarse).abs())
}

/// Midpoint of two points, without the overflow of `0.5 * (a + b)`.
const fn midpoint(
    a: [f64; 2],
    b: [f64; 2],
) -> [f64; 2] {
    [f64::midpoint(a[0], b[0]), f64::midpoint(a[1], b[1])]
}

/// Splits a triangle into its four congruent corner/central children by the
/// edge midpoints.
#[allow(clippy::single_call_fn, reason = "factored helper for readability")] // one adaptive loop; the split is a geometric fact
const fn split_triangle(vertices: &[[f64; 2]; 3]) -> [[[f64; 2]; 3]; 4] {
    let [a, b, c] = *vertices;
    let ab = midpoint(a, b);
    let bc = midpoint(b, c);
    let ca = midpoint(c, a);
    [[a, ab, ca], [ab, b, bc], [ca, bc, c], [ab, bc, ca]]
}

/// Adaptive integration over a planar triangle.
///
/// The panel is the seven-point Dunavant rule of degree five; its error is
/// estimated against the embedded three-point midpoint rule of degree two, and
/// the region with the largest estimate is bisected into four congruent
/// triangles until the summed estimate is below `max(abs_tol, rel_tol * |I|)`
/// or `max_evals` integrand evaluations have been spent. The estimate is a
/// heuristic, not a rigorous bound — the same contract as the box cubature in
/// this module.
///
/// The vertices may be given in either orientation; the affine map uses the
/// absolute area, so the result is the integral over the triangle, not a signed
/// one. A degenerate triangle (zero area) integrates to zero.
#[must_use]
pub fn integrate_triangle<F: Fn(f64, f64) -> f64>(
    f: &F,
    vertices: [[f64; 2]; 3],
    abs_tol: f64,
    rel_tol: f64,
    max_evals: usize,
) -> Integral {
    /// One refined region.
    struct Region {
        vertices: [[f64; 2]; 3],
        value: f64,
        error: f64,
    }

    // Seven Dunavant nodes plus three midpoints.
    const PER_PANEL: usize = 10;

    if triangle_area(&vertices) == 0.0 {
        return Integral {
            value: 0.0,
            error: 0.0,
            evaluations: 0,
            converged: true,
        };
    }
    let tolerance = |value: f64| abs_tol.max(rel_tol * value.abs());
    let (value, error) = triangle_panel(f, &vertices);
    let mut evaluations = PER_PANEL;
    let mut regions = vec![Region {
        vertices,
        value,
        error,
    }];
    let mut total = value;
    let mut total_error = error;
    while total_error > tolerance(total) {
        if evaluations.saturating_add(4 * PER_PANEL) > max_evals {
            break;
        }
        // The region with the largest estimate: splitting it removes the most
        // error per evaluation.
        let mut worst = 0;
        for (index, region) in regions.iter().enumerate() {
            if region.error > regions[worst].error {
                worst = index;
            }
        }
        let parent = regions.swap_remove(worst);
        total -= parent.value;
        total_error -= parent.error;
        for child_vertices in split_triangle(&parent.vertices) {
            let (child_value, child_error) = triangle_panel(f, &child_vertices);
            evaluations += PER_PANEL;
            total += child_value;
            total_error += child_error;
            regions.push(Region {
                vertices: child_vertices,
                value: child_value,
                error: child_error,
            });
        }
    }
    Integral {
        value: total,
        error: total_error,
        evaluations,
        converged: total_error <= tolerance(total),
    }
}

#[cfg(test)]
mod quad_cubature_tests {
    //! Adaptive cubature: known values, honest error estimates, tiling of
    //! the partition, and the cost against a fixed tensor-product rule.
    //!
    //! The three reference integrands on `[0, 1]^2` are
    //! `1/sqrt(x+y) = 8(sqrt 2 - 1)/3` (a corner singularity; the frequently
    //! quoted `8(2 - sqrt 2)/3` is `sqrt 2` times this and is not the value of
    //! this integral), `exp(-100(x^2+y^2)) = pi/400` (a boundary layer of
    //! width 0.1 at the origin) and `(xy)^(-1/2) = 4` (a product corner
    //! singularity).

    #![allow(
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        reason = "indices and arithmetic are bounded by validated dimensions"
    )]
    #![allow(clippy::single_call_fn, reason = "factored helper for readability")]

    use super::*;

    /// `(name, integrand, exact value)` for the reference problems.
    #[allow(clippy::type_complexity, reason = "intentional lint suppression")]
    fn reference_cases() -> [(&'static str, fn(&[f64]) -> f64, f64); 3] {
        [
            (
                "1/sqrt(x+y)",
                |p: &[f64]| 1.0 / (p[0] + p[1]).sqrt(),
                8.0 * (2.0_f64.sqrt() - 1.0) / 3.0,
            ),
            (
                "exp(-100(x^2+y^2))",
                |p: &[f64]| (-100.0 * (p[0] * p[0] + p[1] * p[1])).exp(),
                PI / 400.0,
            ),
            ("(xy)^(-1/2)", |p: &[f64]| 1.0 / (p[0] * p[1]).sqrt(), 4.0),
        ]
    }

    /// `n`-point Gauss-Legendre nodes and weights on `[-1, 1]`
    /// (Newton iteration on the Legendre recurrence).
    fn gauss_legendre(n: usize) -> (Vec<f64>, Vec<f64>) {
        let mut x = vec![0.0; n];
        let mut w = vec![0.0; n];
        for i in 0..n.div_ceil(2) {
            let mut z = (PI * (i as f64 + 0.75) / (n as f64 + 0.5)).cos();
            for _ in 0..100 {
                let (mut p0, mut p1) = (1.0, z);
                for k in 2..=n {
                    let p2 = ((2.0 * k as f64 - 1.0) * z * p1 - (k as f64 - 1.0) * p0) / k as f64;
                    p0 = p1;
                    p1 = p2;
                }
                let dz = p1 / (n as f64 * (z * p1 - p0) / (z * z - 1.0));
                z -= dz;
                if dz.abs() < 1e-16 {
                    break;
                }
            }
            let (mut p0, mut p1) = (1.0, z);
            for k in 2..=n {
                let p2 = ((2.0 * k as f64 - 1.0) * z * p1 - (k as f64 - 1.0) * p0) / k as f64;
                p0 = p1;
                p1 = p2;
            }
            let dp = n as f64 * (z * p1 - p0) / (z * z - 1.0);
            x[i] = z;
            x[n - 1 - i] = -z;
            w[i] = 2.0 / ((1.0 - z * z) * dp * dp);
            w[n - 1 - i] = w[i];
        }
        (x, w)
    }

    /// Fixed `m x m` Gauss-Legendre tensor rule on `[0, 1]^2`; returns the
    /// value and the number of evaluations (`m * m`).
    fn tensor_rule_2d(
        f: fn(&[f64]) -> f64,
        m: usize,
    ) -> (f64, usize) {
        let (x, w) = gauss_legendre(m);
        let mut s = 0.0;
        for i in 0..m {
            for j in 0..m {
                s += w[i] * w[j] * f(&[f64::midpoint(x[i], 1.0), f64::midpoint(x[j], 1.0)]);
            }
        }
        (0.25 * s, m * m)
    }

    #[test]
    fn quad_cubature_known_values_at_1e_8() {
        for (name, f, exact) in reference_cases() {
            let r = cubature_genz_malik(f, &[0.0; 2], &[1.0; 2], 0.0, 1e-8, 4_000_000);
            assert!(r.converged, "{name}: not converged: {r:?}");
            let rel = (r.value - exact).abs() / exact.abs();
            assert!(
                rel <= 1e-8,
                "{name}: relative error {rel:e} (value {:.17e}, exact {exact:.17e}, {r:?})",
                r.value
            );
        }
    }

    #[test]
    fn quad_cubature_error_estimate_is_honest() {
        for (name, f, exact) in reference_cases() {
            for tol in [1e-6, 1e-8] {
                let r = cubature_genz_malik(f, &[0.0; 2], &[1.0; 2], 0.0, tol, 8_000_000);
                assert!(r.converged, "{name} at {tol:e}: not converged: {r:?}");
                let actual = (r.value - exact).abs();
                assert!(r.error > 0.0, "{name} at {tol:e}: zero estimate: {r:?}");
                eprintln!(
                    "{name} tol {tol:e}: rel {:.2e}, estimate {:.2e}, \
                     actual/estimate {:.3}",
                    actual / exact.abs(),
                    r.error / exact.abs(),
                    actual / r.error
                );
                assert!(
                    actual <= 4.0 * r.error + 1e-14 * exact.abs(),
                    "{name} at {tol:e}: actual {actual:e} exceeds 4 * estimate {:e} \
                     (ratio {:.2})",
                    r.error,
                    actual / r.error
                );
            }
        }
    }

    #[test]
    fn quad_cubature_partition_tiles_the_box() {
        // The 2-D run uses the corner singularity so that the partition is
        // actually split (hundreds of regions); the 3-D run checks the
        // tensor-grid initial split and its further bisections.
        #[allow(clippy::type_complexity, reason = "intentional lint suppression")]
        let runs: [(&[f64], &[f64], fn(&[f64]) -> f64, f64); 2] = [
            (
                &[0.0, 0.0],
                &[1.0, 1.0],
                |p: &[f64]| 1.0 / (p[0] + p[1]).sqrt(),
                1e-6,
            ),
            (
                &[-1.0, 0.0, 2.0],
                &[1.0, 3.0, 2.5],
                |p: &[f64]| p.iter().map(|v| v.exp()).product::<f64>(),
                1e-8,
            ),
        ];
        for (lo, hi, f, tol) in runs {
            let (r, regions) = gm_adaptive(&f, lo, hi, 0.0, tol, 400_000);
            assert!(r.converged, "{r:?}");
            assert!(
                regions.len() > 64,
                "no bisection happened: {}",
                regions.len()
            );
            let volume: f64 = lo.iter().zip(hi).map(|(a, b)| b - a).product();
            let mut tiled = 0.0;
            for g in &regions {
                tiled += g.half.iter().map(|h| 2.0 * h).product::<f64>();
                for i in 0..lo.len() {
                    assert!(
                        g.center[i] - g.half[i] >= lo[i] - 1e-15
                            && g.center[i] + g.half[i] <= hi[i] + 1e-15,
                        "region outside the box"
                    );
                }
            }
            assert!(
                (tiled - volume).abs() <= 1e-13 * volume,
                "measure {tiled} != {volume}"
            );
            for (i, a) in regions.iter().enumerate() {
                for b in &regions[i + 1..] {
                    let disjoint = (0..lo.len()).any(|d| {
                        a.center[d] + a.half[d] <= b.center[d] - b.half[d] + 1e-15
                            || b.center[d] + b.half[d] <= a.center[d] - a.half[d] + 1e-15
                    });
                    assert!(disjoint, "two regions overlap: {a:?} {b:?}");
                }
            }
            let values: f64 = regions.iter().map(|g| g.value).sum();
            let errors: f64 = regions.iter().map(|g| g.error).sum();
            assert!((values - r.value).abs() <= 1e-12 * r.value.abs().max(1.0));
            assert!((errors - r.error).abs() <= 1e-12 * r.error.max(1e-300));
        }
    }

    #[test]
    fn quad_one_dimensional_results_are_unchanged() {
        let a = integrate(f64::sin, 0.0, PI, 1e-12);
        assert!((a.value - 2.0).abs() < 1e-11, "{a:?}");
        let b = integrate(|x| 1.0 / (1.0 + x * x), 0.0, 1.0, 1e-12);
        assert!((b.value - PI / 4.0).abs() < 1e-11, "{b:?}");
        let c = tanh_sinh(|x| x.powf(-0.5), 0.0, 1.0, 1e-10);
        assert!((c.value - 2.0).abs() < 1e-9, "{c:?}");
        let d = integrate_gk(|x| x.powi(10), -1.0, 1.0, GkRule::G10K21, 1e-15, 1e-15, 8);
        assert!((d.value - 2.0 / 11.0).abs() < 1e-15, "{d:?}");
    }

    /// The smallest tabulated `m x m` Gauss-Legendre tensor rule that
    /// reaches 1e-8 relative error, with its evaluation count. Returns the
    /// largest tabulated rule (1024x1024) when none does.
    fn smallest_tensor_rule(
        f: fn(&[f64]) -> f64,
        exact: f64,
    ) -> (usize, usize) {
        for m in [16usize, 32, 64, 128, 256, 512, 1024] {
            let (v, evals) = tensor_rule_2d(f, m);
            if (v - exact).abs() <= 1e-8 * exact.abs() {
                return (m, evals);
            }
        }
        (1024, 1024 * 1024)
    }

    #[test]
    fn quad_cubature_beats_the_fixed_tensor_rule_on_singular_integrals() {
        let cases = reference_cases();
        // Corner singularities: the tensor rule converges algebraically, the
        // adaptive rule must win.
        for (name, f, exact) in [cases[0], cases[2]] {
            let (m, evals) = smallest_tensor_rule(f, exact);
            let r = cubature_genz_malik(f, &[0.0; 2], &[1.0; 2], 0.0, 1e-8, 4_000_000);
            assert!(r.converged, "{name}: {r:?}");
            eprintln!(
                "{name}: adaptive {} evaluations vs tensor {m}x{m} = {evals}",
                r.evaluations
            );
            assert!(
                r.evaluations < evals,
                "{name}: adaptive {} evaluations vs tensor {m}x{m} = {evals}",
                r.evaluations
            );
        }
    }

    #[test]
    fn quad_cubature_loses_to_the_tensor_rule_on_a_smooth_integrand() {
        // Expected and documented: the fixed tensor rule converges
        // spectrally on a smooth boundary layer and needs no partition
        // bookkeeping, so it is cheaper than adaptive refinement.
        let (name, f, exact) = reference_cases()[1];
        let (m, evals) = smallest_tensor_rule(f, exact);
        let r = cubature_genz_malik(f, &[0.0; 2], &[1.0; 2], 0.0, 1e-8, 4_000_000);
        assert!(r.converged, "{name}: {r:?}");
        eprintln!(
            "{name}: adaptive {} evaluations vs tensor {m}x{m} = {evals}",
            r.evaluations
        );
        assert!(
            evals < r.evaluations,
            "{name}: expected the tensor rule ({m}x{m} = {evals}) to beat {}",
            r.evaluations
        );
    }
}

#[cfg(test)]
mod monte_variance_tests {
    //! Statistical verification of the variance-reduced Monte Carlo rules.
    //!
    //! Each estimator is run `M = 200` times with independent seeds; the
    //! empirical variance of those replicates is the quantity compared, never
    //! a single run. The reference integrands are fixed and their exact values
    //! are known: `exp(x)` and `x` on `[0, 1]`, a square wave of one period per
    //! stratum, and `x^2` against a standard Gaussian target.

    #![allow(
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        reason = "indices and arithmetic are bounded by validated dimensions"
    )]
    #![allow(clippy::single_call_fn, reason = "factored helper for readability")]

    use super::*;

    /// Independent replicates per estimator.
    const M: usize = 200;

    /// Mean and empirical variance of `M` replicates produced by `run`.
    fn replicate(mut run: impl FnMut(u64) -> f64) -> (f64, f64) {
        let mut vals = Vec::with_capacity(M);
        for i in 0..M {
            vals.push(run(
                0x5EED_0000_u64.wrapping_add((i as u64).wrapping_mul(7919))
            ));
        }
        let nf = M as f64;
        let mean = vals.iter().sum::<f64>() / nf;
        let var = vals.iter().map(|v| (v - mean) * (v - mean)).sum::<f64>() / (nf - 1.0);
        (mean, var)
    }

    /// 95% interval for the ratio of two independent variance estimates of
    /// `M` replicates each, from the delta method on the log ratio
    /// (`2 / (M - 1)` variance per log-variance estimate).
    fn ratio_ci(ratio: f64) -> (f64, f64) {
        let se = (4.0 / (M as f64 - 1.0)).sqrt();
        (ratio * (-1.96 * se).exp(), ratio * (1.96 * se).exp())
    }

    /// Bias of the mean of `M` replicates, in standard errors.
    fn bias_z(
        mean: f64,
        var: f64,
        exact: f64,
    ) -> f64 {
        (mean - exact) / (var / M as f64).sqrt()
    }

    #[test]
    fn monte_plain_value_is_bit_identical() {
        let f = |x: &[f64]| (3.0 * x[0]).exp() + x[1] * x[1];
        let r = monte_carlo(f, &[0.0, 0.0], &[1.0, 2.0], 4096, 42);
        eprintln!("plain: {:.17e} bits {:#018x}", r.value, r.value.to_bits());
        assert_eq!(
            r.value.to_bits(),
            0x402f_4c16_af10_d2ee,
            "value {:.17e}",
            r.value
        );
    }

    #[test]
    fn monte_antithetic_reduces_variance_and_stays_unbiased() {
        let exact = std::f64::consts::E - 1.0;
        let f = |x: &[f64]| x[0].exp();
        let n = 8192;
        let (plain_mean, plain_var) =
            replicate(|seed| monte_carlo(f, &[0.0], &[1.0], n, seed).value);
        let (anti_mean, anti_var) =
            replicate(|seed| monte_carlo_antithetic(f, &[0.0], &[1.0], n / 2, seed).value);
        let ratio = anti_var / plain_var;
        let (lo, hi) = ratio_ci(ratio);
        eprintln!(
            "antithetic: plain var {plain_var:.3e}, antithetic var {anti_var:.3e}, \
             ratio {ratio:.4} [{lo:.4}, {hi:.4}]"
        );
        eprintln!(
            "antithetic: bias z plain {:.2}, antithetic {:.2}",
            bias_z(plain_mean, plain_var, exact),
            bias_z(anti_mean, anti_var, exact)
        );
        assert!(hi < 0.1, "ratio {ratio:.4} [{lo:.4}, {hi:.4}]");
        assert_eq!(
            monte_carlo_antithetic(f, &[0.0], &[1.0], n / 2, 42).evaluations,
            n
        );
        assert!(bias_z(plain_mean, plain_var, exact).abs() < 3.0);
        assert!(bias_z(anti_mean, anti_var, exact).abs() < 3.0);
    }

    #[test]
    fn monte_stratified_helps_a_smooth_integrand() {
        let exact = 0.5;
        let f = |x: &[f64]| x[0];
        let (k, m) = (8usize, 1000usize);
        let n = k * m;
        let (plain_mean, plain_var) =
            replicate(|seed| monte_carlo(f, &[0.0], &[1.0], n, seed).value);
        let (strat_mean, strat_var) =
            replicate(|seed| monte_carlo_stratified(f, &[0.0], &[1.0], k, m, seed).value);
        let ratio = strat_var / plain_var;
        let (lo, hi) = ratio_ci(ratio);
        eprintln!(
            "stratified smooth: plain var {plain_var:.3e}, stratified var {strat_var:.3e}, \
             ratio {ratio:.4} [{lo:.4}, {hi:.4}]"
        );
        eprintln!(
            "stratified smooth: bias z plain {:.2}, stratified {:.2}",
            bias_z(plain_mean, plain_var, exact),
            bias_z(strat_mean, strat_var, exact)
        );
        // The within-cell variance of `x` is `h^2 / 12`, so the ratio is
        // `1 / k^2 = 1/64` up to the noise of the empirical variances.
        assert!(hi < 0.05, "ratio {ratio:.4} [{lo:.4}, {hi:.4}]");
        assert_eq!(
            monte_carlo_stratified(f, &[0.0], &[1.0], k, m, 42).evaluations,
            n
        );
        assert!(bias_z(plain_mean, plain_var, exact).abs() < 3.0);
        assert!(bias_z(strat_mean, strat_var, exact).abs() < 3.0);
    }

    #[test]
    fn monte_stratified_cannot_help_a_discontinuity_finer_than_the_cells() {
        // One period of the square wave per cell: every cell sees the full
        // variance of the integrand, so stratification has nothing to remove.
        let exact = 0.5;
        let f = |x: &[f64]| {
            if (8.0 * x[0]).fract() < 0.5 {
                1.0
            } else {
                0.0
            }
        };
        let (k, m) = (8usize, 1000usize);
        let n = k * m;
        let (plain_mean, plain_var) =
            replicate(|seed| monte_carlo(f, &[0.0], &[1.0], n, seed).value);
        let (strat_mean, strat_var) =
            replicate(|seed| monte_carlo_stratified(f, &[0.0], &[1.0], k, m, seed).value);
        let ratio = strat_var / plain_var;
        let (lo, hi) = ratio_ci(ratio);
        eprintln!(
            "stratified discontinuous: plain var {plain_var:.3e}, stratified var {strat_var:.3e}, \
             ratio {ratio:.4} [{lo:.4}, {hi:.4}]"
        );
        eprintln!(
            "stratified discontinuous: bias z plain {:.2}, stratified {:.2}",
            bias_z(plain_mean, plain_var, exact),
            bias_z(strat_mean, strat_var, exact)
        );
        // No gain: the ratio is one within the noise of the variance estimates.
        assert!(
            (0.6..1.6).contains(&ratio),
            "ratio {ratio:.4} [{lo:.4}, {hi:.4}]"
        );
        assert!(
            lo < 1.0 && hi > 1.0,
            "interval [{lo:.4}, {hi:.4}] excludes one"
        );
        assert!(bias_z(plain_mean, plain_var, exact).abs() < 3.0);
        assert!(bias_z(strat_mean, strat_var, exact).abs() < 3.0);
    }

    #[test]
    fn monte_importance_weights_ess_and_bias() {
        let target = Gaussian::new(0.0, 1.0);
        let n = 200_000;

        // The weight has mean one under the proposal, for every shift.
        for shift in [0.5, 1.0, 1.5] {
            let proposal = Gaussian::new(shift, 1.0);
            let mut rng = Rng::new(4242);
            let (mut sum, mut sum2) = (0.0, 0.0);
            for _ in 0..n {
                let w = target.weight(proposal, proposal.sample(&mut rng));
                sum += w;
                sum2 += w * w;
            }
            let nf = n as f64;
            let mean = sum / nf;
            let mean_sq = mean * mean;
            let var = (sum2 / nf - mean_sq).max(0.0);
            let z = (mean - 1.0) / (var / nf).sqrt();
            eprintln!("importance shift {shift}: mean weight {mean:.6}, z {z:.2}");
            assert!(z.abs() < 3.5, "shift {shift}: mean weight {mean}, z {z}");
        }

        // The effective sample size falls as the shift grows, and at a shift
        // of one it matches the lognormal prediction `n * exp(-shift^2)`.
        let f = |x: f64| x * x;
        let mut ess = Vec::new();
        for shift in [0.0, 0.5, 1.0, 1.5, 2.0, 3.0] {
            let s = importance_sampling_gaussian(f, target, Gaussian::new(shift, 1.0), n, 7);
            eprintln!(
                "importance shift {shift}: value {:.5} +/- {:.5}, ESS {:.0} ({:.4} of n)",
                s.integral.value,
                s.integral.error,
                s.ess,
                s.ess / n as f64
            );
            ess.push(s.ess);
        }
        for pair in ess.windows(2) {
            assert!(pair[1] < pair[0], "ESS not decreasing: {ess:?}");
        }
        let predicted = n as f64 * (-1.0_f64).exp();
        assert!(
            (ess[2] / predicted - 1.0).abs() < 0.1,
            "ESS at shift 1: {}, predicted {predicted}",
            ess[2]
        );

        // Unbiased over 200 replicates at a shift of one: `f = x^2` has
        // target mean one.
        let (mean, var) = replicate(|seed| {
            importance_sampling_gaussian(f, target, Gaussian::new(1.0, 1.0), 5000, seed)
                .integral
                .value
        });
        let z = bias_z(mean, var, 1.0);
        eprintln!("importance shift 1: mean {mean:.5}, var {var:.3e}, bias z {z:.2}");
        assert!(z.abs() < 3.0, "bias z {z}");
    }
}

#[cfg(test)]
mod triangle_tests {
    //! Adaptive triangle quadrature: polynomial exactness of the embedded
    //! Dunavant/midpoint pair, the affine map on a general triangle, adaptive
    //! convergence at a corner singularity and the evaluation budget.

    #![allow(
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        reason = "indices and arithmetic are bounded by validated dimensions"
    )]
    #![allow(clippy::single_call_fn, reason = "factored helper for readability")]

    use super::*;

    /// The integral of `x^i y^j` over the unit right triangle with vertices
    /// `(0,0)`, `(1,0)`, `(0,1)`: `i! j! / (i + j + 2)!`.
    fn unit_moment(
        i: u32,
        j: u32,
    ) -> f64 {
        let factorial = |n: u32| (1..=n).map(f64::from).product::<f64>();
        factorial(i) * factorial(j) / factorial(i.saturating_add(j).saturating_add(2))
    }

    #[test]
    fn the_panel_is_exact_for_polynomials_of_degree_five() {
        let vertices = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        let cases = [
            (0_u32, 0_u32),
            (1, 0),
            (0, 1),
            (2, 0),
            (1, 1),
            (0, 2),
            (3, 0),
            (2, 1),
            (1, 2),
            (0, 3),
            (5, 0),
            (0, 5),
        ];
        for (i, j) in cases {
            let f = |x: f64, y: f64| x.powi(i as i32) * y.powi(j as i32);
            let want = unit_moment(i, j);
            // The fixed panel is the exact rule: this is the property that
            // matters, independent of the adaptive error estimate.
            let (panel, _) = triangle_panel(&f, &vertices);
            assert!(
                (panel - want).abs() <= 1e-13 * want,
                "{i},{j}: panel {panel} vs {want}"
            );
            // For total degree 2 the embedded midpoint rule is exact too, so
            // the estimate vanishes; for higher degrees it is merely small and
            // the adaptive loop refines until it is below a realistic
            // tolerance. Either way the value is the exact integral.
            let (abs_tol, rel_tol) = if i + j <= 2 {
                (1e-13, 1e-13)
            } else {
                (0.0, 1e-3)
            };
            let result = integrate_triangle(&f, vertices, abs_tol, rel_tol, 100_000);
            assert!(result.converged, "{i},{j}: {result:?}");
            assert!(
                (result.value - want).abs() <= 1e-12 * want,
                "{i},{j}: {} vs {want}",
                result.value
            );
        }
    }

    #[test]
    #[allow(clippy::type_complexity, reason = "intentional lint suppression")] // (name, integrand, exact value) cases in one table
    fn the_affine_map_integrates_a_general_triangle() {
        // Vertices (1,1), (4,1), (1,3): area 3, centroid (2, 5/3).
        let vertices = [[1.0, 1.0], [4.0, 1.0], [1.0, 3.0]];
        let area = 3.0;
        let xs = [1.0, 4.0, 1.0];
        let ys = [1.0, 1.0, 3.0];
        let mean = |values: [f64; 3]| values.iter().sum::<f64>() / 3.0;
        let mean_square = |values: [f64; 3]| {
            (values.iter().map(|v| v * v).sum::<f64>()
                + values[0] * values[1]
                + values[1] * values[2]
                + values[2] * values[0])
                / 6.0
        };
        let mean_product = {
            let diagonal = xs[0] * ys[0] + xs[1] * ys[1] + xs[2] * ys[2];
            let off = xs[0] * ys[1]
                + xs[0] * ys[2]
                + xs[1] * ys[0]
                + xs[1] * ys[2]
                + xs[2] * ys[0]
                + xs[2] * ys[1];
            (diagonal / 6.0) + (off / 12.0)
        };
        let cases: [(&str, fn(f64, f64) -> f64, f64); 4] = [
            ("1", |_, _| 1.0, area),
            ("x", |x, _| x, area * mean(xs)),
            ("x^2", |x, _| x * x, area * mean_square(xs)),
            ("x*y", |x, y| x * y, area * mean_product),
        ];
        for (name, f, want) in cases {
            let result = integrate_triangle(&f, vertices, 1e-13, 1e-3, 100_000);
            assert!(result.converged, "{name}: {result:?}");
            assert!(
                (result.value - want).abs() <= 1e-12 * want,
                "{name}: {} vs {want}",
                result.value
            );
        }
        // Either orientation gives the same (unsigned) integral.
        let reversed = [vertices[0], vertices[2], vertices[1]];
        let forward = integrate_triangle(&|x, _| x, vertices, 1e-13, 1e-13, 100_000);
        let backward = integrate_triangle(&|x, _| x, reversed, 1e-13, 1e-13, 100_000);
        assert!((forward.value - backward.value).abs() <= 1e-12 * forward.value);
        // A degenerate triangle has zero area.
        let flat = integrate_triangle(
            &|x, y| x + y,
            [[0.0, 0.0], [1.0, 1.0], [2.0, 2.0]],
            1e-13,
            1e-13,
            1_000,
        );
        assert_eq!(flat.value, 0.0);
        assert_eq!(flat.evaluations, 0);
    }

    #[test]
    fn a_corner_singularity_converges_adaptively() {
        // int int (x + y)^(-1/2) over the unit triangle = 2/3.
        let f = |x: f64, y: f64| (x + y).powf(-0.5);
        let result =
            integrate_triangle(&f, [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], 0.0, 1e-7, 400_000);
        let want = 2.0 / 3.0;
        assert!(
            (result.value - want).abs() <= 1e-7,
            "{} vs {want}",
            result.value
        );
        assert!(result.converged, "{result:?}");
        assert!(result.evaluations < 400_000, "{}", result.evaluations);
    }

    #[test]
    fn the_evaluation_budget_is_respected() {
        let f = |x: f64, y: f64| (x * y).sqrt();
        let result = integrate_triangle(&f, [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]], 0.0, 1e-16, 30);
        assert!(!result.converged, "{result:?}");
        assert_eq!(result.evaluations, 10, "the initial panel only");
        assert!(result.error > 0.0);
    }
}

#[cfg(test)]
mod rule_cache_and_parallel_tests {
    //! Cached quadrature rules and the parallel rule evaluators.

    #![allow(
        clippy::indexing_slicing,
        clippy::arithmetic_side_effects,
        reason = "indices and arithmetic are bounded by validated dimensions"
    )]

    use super::*;

    fn bits(values: &[f64]) -> Vec<u64> {
        values.iter().map(|value| value.to_bits()).collect()
    }

    #[test]
    fn cached_rules_match_a_fresh_build_and_hit_the_cache() {
        let n = 96;
        let fresh = crate::kernels::reuse::build_gauss_legendre_rule(n);
        let first = gauss_legendre_rule(n);
        let second = gauss_legendre_rule(n);
        assert_eq!(bits(&first.0), bits(&fresh.0));
        assert_eq!(bits(&first.1), bits(&fresh.1));
        assert_eq!(bits(&first.0), bits(&second.0));
        assert_eq!(bits(&first.1), bits(&second.1));

        let fresh_cc = crate::kernels::reuse::build_clenshaw_curtis_rule(96);
        let cc_first = clenshaw_curtis_rule(96);
        let cc_second = clenshaw_curtis_rule(96);
        assert_eq!(bits(&cc_first.0), bits(&fresh_cc.0));
        assert_eq!(bits(&cc_first.1), bits(&fresh_cc.1));
        assert_eq!(bits(&cc_first.0), bits(&cc_second.0));
        assert_eq!(bits(&cc_first.1), bits(&cc_second.1));

        // The plan-cache hit counter only grows, so a lower bound is safe even
        // when other tests share the process-wide pool.
        let before = crate::kernels::reuse::global_pool().stats().plans.hits;
        let _ = gauss_legendre_rule(n);
        let _ = clenshaw_curtis_rule(96);
        let after = crate::kernels::reuse::global_pool().stats().plans.hits;
        assert!(
            after > before,
            "repeated rule requests must be served by the cache"
        );
    }

    #[test]
    fn parallel_rules_are_bit_identical_to_the_serial_rule() {
        let f = |x: f64| (3.0 * x).sin() * (-x * x).exp();
        for n in [64_usize, 257] {
            let serial = gauss_legendre(f, -1.0, 1.0, n);
            let one =
                crate::execution::with_scoped_pool(Some(1), || gauss_legendre_par(f, -1.0, 1.0, n));
            let four =
                crate::execution::with_scoped_pool(Some(4), || gauss_legendre_par(f, -1.0, 1.0, n));
            assert_eq!(one.to_bits(), serial.to_bits());
            assert_eq!(four.to_bits(), serial.to_bits());
        }
        for n in [64_usize, 256] {
            let serial = clenshaw_curtis(f, -1.0, 1.0, n);
            let one = crate::execution::with_scoped_pool(Some(1), || {
                clenshaw_curtis_par(f, -1.0, 1.0, n)
            });
            let four = crate::execution::with_scoped_pool(Some(4), || {
                clenshaw_curtis_par(f, -1.0, 1.0, n)
            });
            assert_eq!(one.to_bits(), serial.to_bits());
            assert_eq!(four.to_bits(), serial.to_bits());
        }
    }
}
