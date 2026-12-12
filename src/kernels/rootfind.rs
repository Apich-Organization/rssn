//! Scalar and system root finding, polynomial roots, homotopy continuation.
//!
//! # Root finding and nonlinear systems
//!
//! * scalar: Brent's method, Halley's method, damped Newton with
//!   bracketing safeguard;
//! * polynomials: Aberth-Ehrlich simultaneous iteration (complex roots)
//!   and companion-matrix eigenvalues;
//! * systems: Newton with backtracking line search, Broyden's method,
//!   column-scaled damped least squares using augmented SVD, and homotopy continuation for polynomial
//!   systems of one complex variable per equation (total-degree start
//!   system) via [`homotopy_univariate`], and square multivariate
//!   polynomial systems via [`homotopy_system`] (total-degree start
//!   system, gamma trick, RK4 predictor / Newton corrector tracking; the
//!   projective, endgame-equipped solver with solutions at infinity and
//!   path-jumping protection is [`crate::kernels::homotopy`]);
//! * polynomial roots by the three-stage Jenkins-Traub algorithm
//!   ([`polynomial_roots_jenkins_traub`]).
//!
//! The least-squares solver uses dense augmented SVD and seeks a local
//! stationary point; it does not enforce bounds or prove global optimality.
//! Finite differences may fail when no representable admissible perturbation
//! exists. Solver statuses distinguish convergence from budget/stagnation.

#[path = "rootfind/least_squares.rs"]
mod least_squares;
pub use least_squares::LeastSquaresError;
pub use least_squares::LeastSquaresJacobian;
pub use least_squares::LeastSquaresOptions;
pub use least_squares::LeastSquaresResult;
pub use least_squares::LeastSquaresStatus;
pub use least_squares::least_squares;

use crate::kernels::dense::Mat;
use crate::kernels::dense::{
    self,
};

/// Failure modes of the iterative solvers.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RootError {
    /// The interval does not bracket a sign change.
    NotBracketed,
    /// The iteration limit was reached.
    NoConvergence,
    /// A singular Jacobian / derivative was met.
    Singular,
    /// Invalid input (empty, wrong length, ...).
    Invalid,
}

/// A root estimate and its final interval from [`brent_with_bracket`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BrentRoot {
    /// Best evaluated estimate.
    pub root: f64,
    /// Final endpoints in increasing order, or a single exact root repeated.
    pub bracket: [f64; 2],
    /// Number of calls to the function, including the initial endpoints.
    pub evaluations: usize,
}

/// Brent's method on a bracketing interval `[a, b]`.
///
/// # Errors
/// [`RootError::NotBracketed`] if the endpoints have the same nonzero sign,
/// [`RootError::Invalid`] for non-finite inputs, non-positive tolerance, or
/// non-finite callback values, and [`RootError::NoConvergence`] at the limit.
pub fn brent<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    tol: f64,
    max_iter: usize,
) -> Result<f64, RootError> {
    brent_with_bracket(f, a, b, tol, max_iter).map(|result| result.root)
}

/// Brent's method with the final interval and function evaluation count.
///
/// The endpoints can be in either order. On a successful non-exact solve,
/// their values still have opposite signs. Convergence occurs when the
/// absolute interval width is less than `tol` or no representable point
/// remains inside the bracket.
///
/// # Errors
/// See [`brent`].
#[allow(
    clippy::float_cmp,
    reason = "Detect exact zeros and intervals without a representable interior point."
)]
pub fn brent_with_bracket<F: Fn(f64) -> f64>(
    f: F,
    a: f64,
    b: f64,
    tol: f64,
    max_iter: usize,
) -> Result<BrentRoot, RootError> {
    if !a.is_finite() || !b.is_finite() || !tol.is_finite() || tol <= 0.0 {
        return Err(RootError::Invalid);
    }
    let (mut a, mut b) = (a, b);
    let (mut fa, mut fb) = (f(a), f(b));
    if !fa.is_finite() || !fb.is_finite() {
        return Err(RootError::Invalid);
    }
    let found = |root, left: f64, right: f64, evaluations| {
        BrentRoot {
            root,
            bracket: [left.min(right), left.max(right)],
            evaluations,
        }
    };
    if fa == 0.0 {
        return Ok(found(a, a, a, 2));
    }
    if fb == 0.0 {
        return Ok(found(b, b, b, 2));
    }
    if fa.is_sign_positive() == fb.is_sign_positive() {
        return Err(RootError::NotBracketed);
    }
    if fa.abs() < fb.abs() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut fa, &mut fb);
    }
    let (mut c, mut fc) = (a, fa);
    let mut d = c;
    let mut bisected = true;
    for step in 0..max_iter {
        if (b - a).abs() < tol {
            return Ok(found(b, a, b, step.saturating_add(2)));
        }
        let mut s = if !crate::kernels::exact_eq(fa, fc) && !crate::kernels::exact_eq(fb, fc) {
            brent_interpolate((a, fa), (b, fb), (c, fc))
        } else {
            brent_secant(a, b, fa, fb)
        };
        let offset = 0.75 * a + 0.25 * b;
        let (lo, hi) = if offset < b {
            (offset, b)
        } else {
            (b, offset)
        };
        let (recent, earlier) = if bisected { (b, c) } else { (c, d) };
        let distance = (recent - earlier).abs();
        let limit = if distance.is_finite() {
            0.5 * distance
        } else {
            (0.5 * recent - 0.5 * earlier).abs()
        };
        bisected = !(s > lo && s < hi) || (s - b).abs() >= limit || distance < tol;
        if bisected {
            s = f64::midpoint(a, b);
        }
        if s == a || s == b {
            return Ok(found(b, a, b, step.saturating_add(2)));
        }
        let fs = f(s);
        if !fs.is_finite() {
            return Err(RootError::Invalid);
        }
        if fs == 0.0 {
            return Ok(found(s, s, s, step.saturating_add(3)));
        }
        d = c;
        c = b;
        fc = fb;
        if fa.is_sign_positive() == fs.is_sign_positive() {
            a = s;
            fa = fs;
        } else {
            b = s;
            fb = fs;
        }
        if fa.abs() < fb.abs() {
            std::mem::swap(&mut a, &mut b);
            std::mem::swap(&mut fa, &mut fb);
        }
    }
    Err(RootError::NoConvergence)
}

fn ratio_of_difference(
    value: f64,
    lhs: f64,
    rhs: f64,
) -> f64 {
    let difference = lhs - rhs;
    if difference.is_finite() {
        value / difference
    } else {
        (0.5 * value) / (0.5 * lhs - 0.5 * rhs)
    }
}

fn brent_secant(
    a: f64,
    b: f64,
    fa: f64,
    fb: f64,
) -> f64 {
    let weight = ratio_of_difference(fb, fb, fa);
    let span = a - b;
    if weight.is_normal() {
        if span.is_finite() {
            return b + weight * span;
        }
        return (1.0 - weight) * b + weight * a;
    }
    // When the weight underflows, its product with a large span can still
    // be representable. The omitted correction to 1 + |fb/fa| rounds to 1.
    let (distance, scale) = if span.is_finite() {
        (span.abs(), 1.0)
    } else {
        ((0.5 * a - 0.5 * b).abs(), 2.0)
    };
    let step =
        crate::kernels::numeric_common::scale_product(distance, &[fb.abs(), scale], &[fa.abs()])
            .unwrap_or(f64::NAN);
    b + step.copysign(span)
}

fn brent_interpolate(
    (a, fa): (f64, f64),
    (b, fb): (f64, f64),
    (c, fc): (f64, f64),
) -> f64 {
    // Factor out the weight common to the two displacements from b.
    // Forming the remaining factors as ratios avoids residual products.
    let common = ratio_of_difference(fb, fa, fc);
    let left = ratio_of_difference(fc, fa, fb);
    let right = ratio_of_difference(fa, fc, fb);
    let candidate = b + common * ((a - b) * left - (c - b) * right);
    if candidate.is_finite() {
        return candidate;
    }
    let scale = a.abs().max(b.abs()).max(c.abs());
    let b_scaled = b / scale;
    scale * (b_scaled + common * ((a / scale - b_scaled) * left - (c / scale - b_scaled) * right))
}

/// Halley's method (cubic convergence) using `f`, `f'` and `f''`.
///
/// # Errors
/// [`RootError::NoConvergence`] / [`RootError::Singular`].
pub fn halley<F, D, E>(
    f: F,
    df: D,
    d2f: E,
    x0: f64,
    tol: f64,
    max_iter: usize,
) -> Result<f64, RootError>
where
    F: Fn(f64) -> f64,
    D: Fn(f64) -> f64,
    E: Fn(f64) -> f64,
{
    if !x0.is_finite() || !tol.is_finite() || tol <= 0.0 {
        return Err(RootError::Invalid);
    }
    let mut x = x0;
    for _ in 0..max_iter {
        let (fx, dfx, d2) = (f(x), df(x), d2f(x));
        if !fx.is_finite() || !dfx.is_finite() || !d2.is_finite() {
            return Err(RootError::Invalid);
        }
        if fx == 0.0 {
            return Ok(x);
        }
        if dfx == 0.0 {
            return Err(RootError::Singular);
        }
        let denom = 2.0 * dfx * dfx - fx * d2;
        if denom == 0.0 {
            return Err(RootError::Singular);
        }
        let dx = 2.0 * fx * dfx / denom;
        if !dx.is_finite() {
            return Err(RootError::Invalid);
        }
        x -= dx;
        if !x.is_finite() {
            return Err(RootError::Invalid);
        }
        if dx.abs() <= tol * (1.0 + x.abs()) {
            let fx_new = f(x);
            if !fx_new.is_finite() {
                return Err(RootError::Invalid);
            }
            if fx_new.abs() <= tol || (fx_new.abs() <= 1e-12 && fx_new.abs() <= 1e-6 * fx.abs()) {
                return Ok(x);
            }
            if dx == 0.0 {
                return Err(RootError::NoConvergence);
            }
        }
    }
    Err(RootError::NoConvergence)
}

/// Safeguarded Newton on a sign-changing bracket `[a, b]`.
///
/// Newton steps must lie in the central half of the current bracket;
/// otherwise bisection guarantees progress. Convergence uses bracket width,
/// not the Newton step size, which can be tiny far from a root. `tol` is a
/// relative/absolute width tolerance scaled by `1 + |x|`.
///
/// # Errors
/// [`RootError::NotBracketed`] / [`RootError::NoConvergence`].
/// [`RootError::Invalid`] for non-finite inputs, function or derivative values,
/// or a non-positive tolerance.
// Equality detects an unrepresentable step/interval endpoint, not approximate convergence.
#[allow(clippy::float_cmp, reason = "intentional lint suppression")]
pub fn newton_bracketed<F: Fn(f64) -> f64, D: Fn(f64) -> f64>(
    f: F,
    df: D,
    a: f64,
    b: f64,
    tol: f64,
    max_iter: usize,
) -> Result<f64, RootError> {
    if !a.is_finite() || !b.is_finite() || !tol.is_finite() || tol <= 0.0 {
        return Err(RootError::Invalid);
    }
    let (mut lo, mut hi) = (a, b);
    let (mut flo, mut fhi) = (f(lo), f(hi));
    if !flo.is_finite() || !fhi.is_finite() {
        return Err(RootError::Invalid);
    }
    if flo == 0.0 {
        return Ok(lo);
    }
    if fhi == 0.0 {
        return Ok(hi);
    }
    if flo.is_sign_positive() == fhi.is_sign_positive() {
        return Err(RootError::NotBracketed);
    }
    if flo > 0.0 {
        std::mem::swap(&mut lo, &mut hi);
        std::mem::swap(&mut flo, &mut fhi);
    }
    let mut x = f64::midpoint(lo, hi);
    for _ in 0..max_iter {
        let fx = f(x);
        if !fx.is_finite() {
            return Err(RootError::Invalid);
        }
        if fx == 0.0 {
            return Ok(x);
        }
        if fx < 0.0 {
            lo = x;
            flo = fx;
        } else {
            hi = x;
            fhi = fx;
        }
        let midpoint = f64::midpoint(lo, hi);
        if (hi - lo).abs() <= tol * (1.0 + midpoint.abs()) {
            return Ok(midpoint);
        }
        if midpoint == lo || midpoint == hi {
            // The sign-changing interval has no representable interior point.
            return Ok(if flo.abs() <= fhi.abs() {
                lo
            } else {
                hi
            });
        }
        let d = df(x);
        if !d.is_finite() {
            return Err(RootError::Invalid);
        }
        let nx = if d == 0.0 {
            f64::NAN
        } else {
            x - fx / d
        };
        let (mn, mx) = if lo < hi {
            (lo, hi)
        } else {
            (hi, lo)
        };
        let lower = f64::midpoint(mn, midpoint);
        let upper = f64::midpoint(midpoint, mx);
        x = if nx.is_finite() && nx > lower && nx < upper {
            nx
        } else {
            midpoint
        };
    }
    Err(RootError::NoConvergence)
}

/// Complex number as `(re, im)` helper operations used by the polynomial solvers.
type C = (f64, f64);

fn cmul(
    a: C,
    b: C,
) -> C {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

fn cdiv(
    a: C,
    b: C,
) -> C {
    let d = b.0 * b.0 + b.1 * b.1;
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}

/// Evaluates a polynomial (coefficients in ascending order) and its
/// derivative at a complex point with Horner's scheme.
#[must_use]
pub fn poly_eval_complex(
    coeffs: &[f64],
    z: (f64, f64),
) -> ((f64, f64), (f64, f64)) {
    let mut p = (0.0, 0.0);
    let mut dp = (0.0, 0.0);
    for &c in coeffs.iter().rev() {
        dp = cmul(dp, z);
        dp = (dp.0 + p.0, dp.1 + p.1);
        p = cmul(p, z);
        p.0 += c;
    }
    (p, dp)
}

/// All complex roots of a polynomial (coefficients ascending) by the
/// Aberth-Ehrlich method with Cauchy-bound initial guesses.
///
/// Leading zero coefficients are dropped; roots at zero are handled by
/// the iteration itself.
///
/// # Errors
/// [`RootError::Invalid`] for constant polynomials,
/// [`RootError::NoConvergence`] if 500 iterations do not suffice.
pub fn polynomial_roots_aberth(coeffs: &[f64]) -> Result<Vec<(f64, f64)>, RootError> {
    let mut c = coeffs.to_vec();
    while c.last().is_some_and(|&v| v == 0.0) {
        c.pop();
    }
    if c.len() < 2 {
        return Err(RootError::Invalid);
    }
    let n = c.len() - 1;
    let lead = c[n];
    let cn: Vec<f64> = c.iter().map(|v| v / lead).collect();
    let radius = 1.0 + cn[..n].iter().map(|v| v.abs()).fold(0.0, f64::max);
    let mut z: Vec<C> = (0..n)
        .map(|k| {
            let ang = 2.0 * std::f64::consts::PI * k as f64 / n as f64 + 0.4;
            (radius * 0.5 * ang.cos(), radius * 0.5 * ang.sin())
        })
        .collect();
    for _ in 0..500 {
        let mut maxstep: f64 = 0.0;
        for i in 0..n {
            let (p, dp) = poly_eval_complex(&cn, z[i]);
            if p.0 == 0.0 && p.1 == 0.0 {
                continue;
            }
            let ratio = cdiv(p, dp);
            let mut s = (0.0, 0.0);
            for j in 0..n {
                if j != i {
                    let d = (z[i].0 - z[j].0, z[i].1 - z[j].1);
                    let inv = cdiv((1.0, 0.0), d);
                    s = (s.0 + inv.0, s.1 + inv.1);
                }
            }
            let denom = (
                1.0 - (ratio.0 * s.0 - ratio.1 * s.1),
                -(ratio.0 * s.1 + ratio.1 * s.0),
            );
            let w = cdiv(ratio, denom);
            if !w.0.is_finite() || !w.1.is_finite() {
                continue;
            }
            z[i] = (z[i].0 - w.0, z[i].1 - w.1);
            maxstep = maxstep.max(w.0.hypot(w.1) / (1.0 + z[i].0.hypot(z[i].1)));
        }
        if maxstep < 1e-15 {
            return Ok(z);
        }
    }
    // Accept if residuals are small.
    let ok = z.iter().all(|&zi| {
        let (p, _) = poly_eval_complex(&cn, zi);
        p.0.hypot(p.1) < 1e-8 * (1.0 + zi.0.hypot(zi.1)).powi(n as i32)
    });
    if ok {
        Ok(z)
    } else {
        Err(RootError::NoConvergence)
    }
}

/// Roots of a polynomial as eigenvalues of its companion matrix.
///
/// # Errors
/// [`RootError::Invalid`] for constant polynomials,
/// [`RootError::NoConvergence`] if the QR iteration fails.
pub fn polynomial_roots_companion(coeffs: &[f64]) -> Result<Vec<(f64, f64)>, RootError> {
    let mut c = coeffs.to_vec();
    while c.last().is_some_and(|&v| v == 0.0) {
        c.pop();
    }
    if c.len() < 2 {
        return Err(RootError::Invalid);
    }
    let zero_roots = c.iter().take_while(|&&v| v == 0.0).count();
    let c = &c[zero_roots..];
    if c.len() == 1 {
        return Ok(vec![(0.0, 0.0); zero_roots]);
    }
    let n = c.len() - 1;
    let lead = c[n];
    let ratio = (c[0].abs() / lead.abs()).powf(1.0 / (n as f64));
    let scale = if ratio.is_finite() && ratio > 0.0 {
        ratio.clamp(1e-100, 1e100)
    } else {
        1.0
    };
    let mut m = Mat::zeros(n, n);
    for i in 1..n {
        m.set(i, i - 1, 1.0);
    }
    let lead_scaled = lead * scale.powi(n as i32);
    for i in 0..n {
        let coeff_scaled = c[i] * scale.powi(i as i32);
        let entry = -coeff_scaled / lead_scaled;
        if !entry.is_finite() {
            return Err(RootError::Invalid);
        }
        m.set(i, n - 1, entry);
    }
    let mut roots: Vec<C> = dense::eigenvalues(&m)
        .map_err(|_| RootError::NoConvergence)?
        .into_iter()
        .map(|(re, im)| (re * scale, im * scale))
        .collect();

    // Polish companion eigenvalues against the original deflated monic polynomial
    // via Aberth-Ehrlich so ill-conditioned small roots (e.g. x^2 + 1e8 x + 1)
    // are not lost to QR rounding error.
    let cn: Vec<f64> = c.iter().map(|v| v / lead).collect();
    if cn.iter().all(|v| v.is_finite()) {
        for i in 0..n {
            for j in 0..i {
                let d = (roots[i].0 - roots[j].0).hypot(roots[i].1 - roots[j].1);
                if d <= 1e-15 * (1.0 + roots[i].0.hypot(roots[i].1)) {
                    let nudge = 1e-12 * (1.0 + roots[i].0.hypot(roots[i].1));
                    let ang = (i as f64) * 1.3 + 0.7;
                    roots[i] = (
                        roots[i].0 + nudge * ang.cos(),
                        roots[i].1 + nudge * ang.sin(),
                    );
                    break;
                }
            }
        }
        let max_residual = |zs: &[C]| -> f64 {
            zs.iter()
                .map(|&zi| {
                    let (p, _) = poly_eval_complex(&cn, zi);
                    p.0.hypot(p.1)
                })
                .fold(0.0, f64::max)
        };
        let initial_res = max_residual(&roots);
        let mut polished = roots.clone();
        for _ in 0..64 {
            let mut maxstep: f64 = 0.0;
            for i in 0..n {
                let (p, dp) = poly_eval_complex(&cn, polished[i]);
                if p.0 == 0.0 && p.1 == 0.0 {
                    continue;
                }
                let step_ratio = cdiv(p, dp);
                let mut s = (0.0, 0.0);
                for j in 0..n {
                    if j != i {
                        let d = (polished[i].0 - polished[j].0, polished[i].1 - polished[j].1);
                        let inv = cdiv((1.0, 0.0), d);
                        s = (s.0 + inv.0, s.1 + inv.1);
                    }
                }
                let denom = (
                    1.0 - (step_ratio.0 * s.0 - step_ratio.1 * s.1),
                    -(step_ratio.0 * s.1 + step_ratio.1 * s.0),
                );
                let w = cdiv(step_ratio, denom);
                if !w.0.is_finite() || !w.1.is_finite() {
                    continue;
                }
                polished[i] = (polished[i].0 - w.0, polished[i].1 - w.1);
                maxstep = maxstep.max(w.0.hypot(w.1) / (1.0 + polished[i].0.hypot(polished[i].1)));
            }
            if maxstep < 1e-15 {
                break;
            }
        }
        let polished_res = max_residual(&polished);
        if polished_res.is_finite() && (!initial_res.is_finite() || polished_res <= initial_res) {
            roots = polished;
        }
    }
    roots.extend(std::iter::repeat_n((0.0, 0.0), zero_roots));
    Ok(roots)
}

/// Result of a nonlinear-system solve.
#[derive(Debug, Clone, PartialEq)]
pub struct SystemSolution {
    /// The approximate root.
    pub x: Vec<f64>,
    /// Infinity norm for system roots; Euclidean norm for least squares.
    pub residual: f64,
    /// Iterations used.
    pub iterations: usize,
}

fn norm_inf(v: &[f64]) -> f64 {
    v.iter().fold(0.0, |a, &b| a.max(b.abs()))
}

/// Forward-difference Jacobian of `f: R^n -> R^m` at `x`.
///
/// This compatibility function returns a same-shaped NaN matrix when a
/// callback is malformed or a derivative cannot be represented. Prefer
/// [`try_numerical_jacobian`] when the failure reason is needed.
pub fn numerical_jacobian<F: Fn(&[f64]) -> Vec<f64>>(
    f: &F,
    x: &[f64],
    fx: &[f64],
) -> Mat {
    try_numerical_jacobian(f, x, fx).unwrap_or_else(|_| {
        let Some(length) = fx.len().checked_mul(x.len()) else {
            return Mat {
                rows: 0,
                cols: 0,
                data: Vec::new(),
            };
        };
        Mat {
            rows: fx.len(),
            cols: x.len(),
            data: vec![f64::NAN; length],
        }
    })
}

/// Validated forward-difference Jacobian, with a backward-side retry at domain
/// boundaries and checked callback length and representability.
///
/// # Errors
/// [`RootError::Invalid`] if inputs, samples, shape or a derivative are invalid.
pub fn try_numerical_jacobian<F: Fn(&[f64]) -> Vec<f64>>(
    f: &F,
    x: &[f64],
    fx: &[f64],
) -> Result<Mat, RootError> {
    let n = x.len();
    let m = fx.len();
    if n == 0 || m == 0 || m.checked_mul(n).is_none() || x.iter().chain(fx).any(|v| !v.is_finite())
    {
        return Err(RootError::Invalid);
    }
    let mut j = Mat::zeros(m, n);
    let mut trial = x.to_vec();
    for col in 0..n {
        let h = f64::EPSILON.sqrt() * x[col].abs().max(1.0);
        let mut sample = None;
        for sign in [1.0_f64, -1.0] {
            trial[col] = sign.mul_add(h, x[col]);
            let delta = trial[col] - x[col];
            if !trial[col].is_finite() || !delta.is_finite() || delta == 0.0 {
                continue;
            }
            let values = f(&trial);
            if values.len() != m {
                return Err(RootError::Invalid);
            }
            if values.iter().all(|v| v.is_finite()) {
                sample = Some((values, delta));
                break;
            }
        }
        trial[col] = x[col];
        let Some((values, delta)) = sample else {
            return Err(RootError::Invalid);
        };
        for row in 0..m {
            let derivative = (values[row] - fx[row]) / delta;
            if !derivative.is_finite() {
                return Err(RootError::Invalid);
            }
            j.set(row, col, derivative);
        }
    }
    Ok(j)
}
fn valid_system_input(
    x: &[f64],
    tol: f64,
) -> bool {
    !x.is_empty()
        && x.iter().all(|v| v.is_finite())
        && tol.is_finite()
        && tol >= 0.0
        && x.len().checked_mul(x.len()).is_some()
}
fn valid_system_values(
    values: &[f64],
    n: usize,
) -> bool {
    values.len() == n && values.iter().all(|v| v.is_finite())
}

/// Newton's method for `f(x) = 0` with a backtracking (Armijo) line search
/// on `|f|^2`. Pass `jac = None` to use finite differences.
///
/// # Errors
/// [`RootError::Singular`] on a singular Jacobian,
/// [`RootError::NoConvergence`] when the iteration limit is hit.
pub fn newton_system<F, J>(
    f: F,
    jac: Option<&J>,
    x0: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<SystemSolution, RootError>
where
    F: Fn(&[f64]) -> Vec<f64>,
    J: Fn(&[f64]) -> Mat,
{
    if !valid_system_input(x0, tol) {
        return Err(RootError::Invalid);
    }
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    if !valid_system_values(&fx, x.len()) {
        return Err(RootError::Invalid);
    }
    for it in 0..max_iter {
        let r = norm_inf(&fx);
        if r <= tol {
            return Ok(SystemSolution {
                x,
                residual: r,
                iterations: it,
            });
        }
        let j = if let Some(jac) = jac {
            jac(&x)
        } else {
            try_numerical_jacobian(&f, &x, &fx)?
        };
        if j.rows != x.len()
            || j.cols != x.len()
            || j.data.len() != x.len() * x.len()
            || j.data.iter().any(|v| !v.is_finite())
        {
            return Err(RootError::Invalid);
        }
        let lu = dense::lu_factor(&j).map_err(|_| RootError::Singular)?;
        let neg: Vec<f64> = fx.iter().map(|v| -v).collect();
        let step = lu.solve(&neg);
        if step.iter().any(|v| !v.is_finite()) {
            return Err(RootError::Singular);
        }
        let scale = norm_inf(&fx);
        let f0: f64 = fx.iter().map(|v| (v / scale) * (v / scale)).sum();
        let mut t = 1.0;
        let mut accepted = false;
        for _ in 0..40 {
            let xn: Vec<f64> = x.iter().zip(&step).map(|(a, b)| a + t * b).collect();
            if xn.iter().any(|v| !v.is_finite()) {
                t *= 0.5;
                continue;
            }
            let fnw = f(&xn);
            if fnw.len() != x.len() {
                return Err(RootError::Invalid);
            }
            let f1: f64 = fnw.iter().map(|v| (v / scale) * (v / scale)).sum();
            if f1.is_finite() && f1 <= (1.0 - 2e-4 * t) * f0 {
                x = xn;
                fx = fnw;
                accepted = true;
                break;
            }
            t *= 0.5;
        }
        if !accepted {
            return Err(RootError::NoConvergence);
        }
    }
    let r = norm_inf(&fx);
    if r <= tol {
        Ok(SystemSolution {
            x,
            residual: r,
            iterations: max_iter,
        })
    } else {
        Err(RootError::NoConvergence)
    }
}

/// Broyden's "good" method: finite-difference Jacobian at the start, then
/// rank-one updates of its inverse-applied form (Sherman-Morrison on `B`).
///
/// # Errors
/// As [`newton_system`].
pub fn broyden<F: Fn(&[f64]) -> Vec<f64>>(
    f: F,
    x0: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<SystemSolution, RootError> {
    if !valid_system_input(x0, tol) {
        return Err(RootError::Invalid);
    }
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    if !valid_system_values(&fx, n) {
        return Err(RootError::Invalid);
    }
    if norm_inf(&fx) <= tol {
        return Ok(SystemSolution {
            x,
            residual: norm_inf(&fx),
            iterations: 0,
        });
    }
    if max_iter == 0 {
        return Err(RootError::NoConvergence);
    }
    let mut b = dense::lu_factor(&try_numerical_jacobian(&f, &x, &fx)?)
        .map_err(|_| RootError::Singular)?
        .inverse();
    for it in 0..max_iter {
        let r = norm_inf(&fx);
        if r <= tol {
            return Ok(SystemSolution {
                x,
                residual: r,
                iterations: it,
            });
        }
        let step: Vec<f64> = b.matvec(&fx).iter().map(|v| -v).collect();
        let xn: Vec<f64> = x.iter().zip(&step).map(|(a, s)| a + s).collect();
        if xn.iter().any(|v| !v.is_finite()) {
            return Err(RootError::NoConvergence);
        }
        let fnw = f(&xn);
        if fnw.len() != n {
            return Err(RootError::Invalid);
        }
        if fnw.iter().any(|v| !v.is_finite()) {
            return Err(RootError::NoConvergence);
        }
        let y: Vec<f64> = fnw.iter().zip(&fx).map(|(a, c)| a - c).collect();
        let by = b.matvec(&y);
        let sty: f64 = step.iter().zip(&by).map(|(s, v)| s * v).sum();
        if sty.abs() > 1e-300 {
            // B += (s - B y)(s^T B) / (s^T B y)
            let mut stb = vec![0.0; n];
            for j in 0..n {
                for i in 0..n {
                    stb[j] += step[i] * b.at(i, j);
                }
            }
            for i in 0..n {
                let u = (step[i] - by[i]) / sty;
                for j in 0..n {
                    let v = b.at(i, j) + u * stb[j];
                    b.set(i, j, v);
                }
            }
        }
        if b.data.iter().any(|v| !v.is_finite()) {
            return Err(RootError::NoConvergence);
        }
        x = xn;
        fx = fnw;
    }
    let r = norm_inf(&fx);
    if r <= tol {
        Ok(SystemSolution {
            x,
            residual: r,
            iterations: max_iter,
        })
    } else {
        Err(RootError::NoConvergence)
    }
}

/// Powell's trust-region dogleg solver for nonlinear systems `f(x) = 0`.
///
/// # Errors
/// As [`newton_system`].
pub fn dogleg<F: Fn(&[f64]) -> Vec<f64>>(
    f: F,
    x0: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<SystemSolution, RootError> {
    if !valid_system_input(x0, tol) {
        return Err(RootError::Invalid);
    }
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    if !valid_system_values(&fx, n) {
        return Err(RootError::Invalid);
    }
    let norm2 = |v: &[f64]| v.iter().map(|xi| xi * xi).sum::<f64>().sqrt();
    if norm2(&fx) <= tol {
        return Ok(SystemSolution {
            x,
            residual: norm2(&fx),
            iterations: 0,
        });
    }
    let mut delta = 1.0_f64;
    for it in 0..max_iter {
        let f_norm2: f64 = fx.iter().map(|v| v * v).sum();
        if f_norm2.sqrt() <= tol {
            return Ok(SystemSolution {
                x,
                residual: f_norm2.sqrt(),
                iterations: it,
            });
        }
        let j = try_numerical_jacobian(&f, &x, &fx)?;
        let mut g = vec![0.0; n];
        for r in 0..n {
            let fxr = fx.get(r).copied().unwrap_or(0.0);
            for c in 0..n {
                if let Some(gc) = g.get_mut(c) {
                    *gc += j.at(r, c) * fxr;
                }
            }
        }
        let g_norm = norm2(&g);
        if !g_norm.is_finite() || g_norm <= tol * 1e-2 {
            return Err(RootError::NoConvergence);
        }
        let jg = j.matvec(&g);
        let jg_norm2: f64 = jg.iter().map(|v| v * v).sum();
        let alpha_c = if jg_norm2 > 1e-300 {
            (g_norm * g_norm) / jg_norm2
        } else {
            delta / g_norm
        };
        let p_c: Vec<f64> = g.iter().map(|&gi| -alpha_c * gi).collect();
        let neg_fx: Vec<f64> = fx.iter().map(|v| -v).collect();
        let p_gn = dense::solve(&j, &neg_fx).unwrap_or_else(|_| p_c.clone());

        let step = if norm2(&p_gn) <= delta {
            p_gn
        } else if norm2(&p_c) >= delta {
            let scale = delta / norm2(&p_c);
            p_c.iter().map(|&v| v * scale).collect()
        } else {
            let d: Vec<f64> = p_gn.iter().zip(&p_c).map(|(a, b)| a - b).collect();
            let a_q: f64 = d.iter().map(|v| v * v).sum();
            if a_q <= 1e-300 {
                p_c
            } else {
                let b_q: f64 = 2.0 * p_c.iter().zip(&d).map(|(a, b)| a * b).sum::<f64>();
                let c_q: f64 = p_c.iter().map(|v| v * v).sum::<f64>() - delta * delta;
                let disc = (b_q * b_q - 4.0 * a_q * c_q).max(0.0).sqrt();
                let tau = ((-b_q + disc) / (2.0 * a_q)).clamp(0.0, 1.0);
                p_c.iter().zip(&d).map(|(pc, di)| pc + tau * di).collect()
            }
        };

        let step_norm = norm2(&step);
        if !step_norm.is_finite() || step_norm <= f64::EPSILON * norm2(&x).max(1.0) {
            return Err(RootError::NoConvergence);
        }
        let j_step = j.matvec(&step);
        let pred_norm2: f64 = fx.iter().zip(&j_step).map(|(a, b)| (a + b) * (a + b)).sum();
        let pred_red = 0.5 * f_norm2 - 0.5 * pred_norm2;

        let x_cand: Vec<f64> = x.iter().zip(&step).map(|(xi, si)| xi + si).collect();
        if x_cand.iter().any(|v| !v.is_finite()) {
            return Err(RootError::NoConvergence);
        }
        let fx_cand = f(&x_cand);
        if !valid_system_values(&fx_cand, n) {
            return Err(RootError::Invalid);
        }
        let f_cand_norm2: f64 = fx_cand.iter().map(|v| v * v).sum();
        let actual_red = 0.5 * f_norm2 - 0.5 * f_cand_norm2;
        let rho = if pred_red > 0.0 {
            actual_red / pred_red
        } else {
            0.0
        };
        if rho < 0.25 {
            delta *= 0.25;
        } else if rho > 0.75 && (step_norm - delta).abs() <= 1e-10 * delta {
            delta = (2.0 * delta).min(1e6);
        }
        if rho > 1e-4 {
            x = x_cand;
            fx = fx_cand;
        }
        if delta < 1e-15 {
            return Err(RootError::NoConvergence);
        }
    }
    let residual = norm2(&fx);
    if residual <= tol {
        Ok(SystemSolution {
            x,
            residual,
            iterations: max_iter,
        })
    } else {
        Err(RootError::NoConvergence)
    }
}

/// Levenberg-Marquardt for nonlinear least squares `min |f(x)|^2` with a
/// finite-difference Jacobian. Works for `m >= n` residuals.
///
/// # Errors
/// [`RootError::NoConvergence`] when work is exhausted or steps stagnate;
/// [`RootError::Invalid`] for invalid input or malformed residuals and
/// [`RootError::Singular`] if the augmented decomposition fails.
pub fn levenberg_marquardt<F: Fn(&[f64]) -> Vec<f64>>(
    f: F,
    x0: &[f64],
    tol: f64,
    max_iter: usize,
) -> Result<SystemSolution, RootError> {
    let options = LeastSquaresOptions {
        max_iterations: max_iter,
        max_evaluations: usize::MAX,
        residual_tolerance: tol,
        gradient_tolerance: tol * 1e-3,
        step_tolerance: f64::EPSILON,
        ..LeastSquaresOptions::default()
    };
    let result = least_squares(f, None, x0, options).map_err(|error| {
        match error {
            | LeastSquaresError::InvalidInput
            | LeastSquaresError::InvalidResidual
            | LeastSquaresError::InvalidJacobian => RootError::Invalid,
            | LeastSquaresError::Decomposition => RootError::Singular,
        }
    })?;
    if !result.converged() {
        return Err(RootError::NoConvergence);
    }
    Ok(SystemSolution {
        x: result.x,
        residual: result.residual_norm,
        iterations: result.iterations,
    })
}

/// Homotopy continuation for the roots of a real-coefficient polynomial.
///
/// Homotopy continuation for a polynomial with real coefficients: tracks
/// the roots of `H(z, t) = (1-t) * gamma * (z^n - 1) + t * p(z)` from the
/// roots of unity at `t = 0` to those of `p` at `t = 1` with predictor
/// (Euler) and Newton corrector steps and adaptive step size.
///
/// This is the one-variable instance of total-degree homotopy
/// continuation; the random complex `gamma` is fixed (deterministic) so
/// generic paths do not cross.
///
/// # Errors
/// [`RootError::Invalid`] for constant polynomials,
/// [`RootError::NoConvergence`] if a path fails to be tracked.
pub fn homotopy_univariate(coeffs: &[f64]) -> Result<Vec<(f64, f64)>, RootError> {
    let mut c = coeffs.to_vec();
    while c.last().is_some_and(|&v| v == 0.0) {
        c.pop();
    }
    if c.len() < 2 {
        return Err(RootError::Invalid);
    }
    let n = c.len() - 1;
    let lead = c[n];
    let p: Vec<f64> = c.iter().map(|v| v / lead).collect();
    let gamma: C = (0.6049_f64.cos() * 1.3, 0.6049_f64.sin() * 1.3);
    let h = |z: C, t: f64| -> (C, C, C) {
        // value, dH/dz, dH/dt
        let (pv, dpv) = poly_eval_complex(&p, z);
        let mut zn = (1.0, 0.0);
        let mut zn1 = (1.0, 0.0);
        for k in 0..n {
            if k == n - 1 {
                zn1 = zn;
            }
            zn = cmul(zn, z);
        }
        let g = ((zn.0 - 1.0), zn.1);
        let dg = (n as f64 * zn1.0, n as f64 * zn1.1);
        let gg = cmul(gamma, g);
        let gd = cmul(gamma, dg);
        let val = ((1.0 - t) * gg.0 + t * pv.0, (1.0 - t) * gg.1 + t * pv.1);
        let dz = ((1.0 - t) * gd.0 + t * dpv.0, (1.0 - t) * gd.1 + t * dpv.1);
        let dt = (pv.0 - gg.0, pv.1 - gg.1);
        (val, dz, dt)
    };
    let mut roots = Vec::with_capacity(n);
    for k in 0..n {
        let ang = 2.0 * std::f64::consts::PI * k as f64 / n as f64;
        let mut z: C = (ang.cos(), ang.sin());
        let mut t = 0.0;
        let mut dt: f64 = 0.02;
        let mut guard = 0;
        while t < 1.0 {
            guard += 1;
            if guard > 200_000 {
                return Err(RootError::NoConvergence);
            }
            let step = dt.min(1.0 - t);
            let (_, dz, dtv) = h(z, t);
            let tangent = cdiv(dtv, dz);
            let mut zn = (z.0 - step * tangent.0, z.1 - step * tangent.1);
            let tn = t + step;
            let mut ok = false;
            for _ in 0..6 {
                let (v, d, _) = h(zn, tn);
                let corr = cdiv(v, d);
                zn = (zn.0 - corr.0, zn.1 - corr.1);
                if corr.0.hypot(corr.1) < 1e-13 * (1.0 + zn.0.hypot(zn.1)) {
                    ok = true;
                    break;
                }
            }
            let jump = (zn.0 - z.0).hypot(zn.1 - z.1);
            if ok && jump < 0.3 * (1.0 + z.0.hypot(z.1)) && zn.0.is_finite() {
                z = zn;
                t = tn;
                dt = (dt * 1.5).min(0.05);
            } else {
                dt *= 0.5;
                if dt < 1e-14 {
                    return Err(RootError::NoConvergence);
                }
            }
        }
        // Final polish on the target polynomial.
        for _ in 0..5 {
            let (v, d) = poly_eval_complex(&p, z);
            if d.0 == 0.0 && d.1 == 0.0 {
                break;
            }
            let corr = cdiv(v, d);
            z = (z.0 - corr.0, z.1 - corr.1);
        }
        roots.push(z);
    }
    Ok(roots)
}

// ------------------------------------------------------------------
// Jenkins-Traub three-stage polynomial root finder
// ------------------------------------------------------------------

type Cx = num_complex::Complex64;

/// Horner division of a descending-order polynomial by `(z - s)`:
/// returns the quotient and the remainder (the value at `s`).
fn jt_quot(
    p: &[Cx],
    s: Cx,
) -> (Vec<Cx>, Cx) {
    let mut q = Vec::with_capacity(p.len().saturating_sub(1));
    let mut acc = Cx::new(0.0, 0.0);
    for (i, &c) in p.iter().enumerate() {
        acc = acc * s + c;
        if i + 1 < p.len() {
            q.push(acc);
        }
    }
    (q, acc)
}

fn jt_eval(
    p: &[Cx],
    s: Cx,
) -> Cx {
    p.iter().fold(Cx::new(0.0, 0.0), |a, &c| a * s + c)
}

/// Lower bound on the moduli of the roots (Cauchy), by bisection on
/// `sum_{i>=1} |a_i| x^i = |a_0|`; `p` is in descending order with a
/// non-zero constant term.
fn jt_lower_bound(p: &[Cx]) -> f64 {
    let n = p.len() - 1;
    let a0 = p[n].norm();
    let lead = p[0].norm();
    let hi0 = 1.0 + p[1..].iter().map(|c| c.norm() / lead).fold(0.0, f64::max);
    let g = |x: f64| {
        let mut acc = 0.0;
        for c in &p[..n] {
            acc = (acc + c.norm()) * x;
        }
        acc - a0
    };
    let (mut lo, mut hi) = (0.0, hi0.max(1e-300));
    for _ in 0..200 {
        let mid = f64::midpoint(lo, hi);
        if g(mid) > 0.0 {
            hi = mid;
        } else {
            lo = mid;
        }
    }
    lo
}

/// `H_{new}` from `H` at shift `s` (normalised form `qp + t * qh`).
/// Returns `(H_new, flag)`; `flag` is true when `H(s)` vanishes.
fn jt_next_h(
    p_q: &[Cx],
    pv: Cx,
    h: &[Cx],
    s: Cx,
) -> (Vec<Cx>, bool) {
    let eta = f64::EPSILON;
    let (qh, hv) = jt_quot(h, s);
    let n = p_q.len(); // = deg P = number of coefficients of H
    let tiny = hv.norm() <= eta * 10.0 * h[h.len() - 1].norm();
    let mut out = vec![Cx::new(0.0, 0.0); n];
    if tiny {
        out[1..n].copy_from_slice(&qh[..(n - 1)]);
    } else {
        let t = -pv / hv;
        out[0] = p_q[0];
        for j in 1..n {
            out[j] = t * qh[j - 1] + p_q[j];
        }
    }
    (out, tiny)
}

/// Newton-like correction `t = -P(s)/H(s)`; returns `(t, vanished)`.
fn jt_calct(
    h: &[Cx],
    s: Cx,
    pv: Cx,
) -> (Cx, bool) {
    let hv = jt_eval(h, s);
    let tiny = hv.norm() <= f64::EPSILON * 10.0 * h[h.len() - 1].norm();
    if tiny {
        (Cx::new(0.0, 0.0), true)
    } else {
        (-pv / hv, false)
    }
}

fn jt_converged(
    p: &[Cx],
    s: Cx,
) -> (bool, f64) {
    let eta = f64::EPSILON;
    let mre = 2.0 * 2.0_f64.sqrt() * eta;
    let (_, pv) = jt_quot(p, s);
    let mut e = p[0].norm() * mre / (eta + mre);
    let mut acc = Cx::new(0.0, 0.0);
    for &c in p {
        acc = acc * s + c;
        e = e * s.norm() + acc.norm();
    }
    let errev = e * (eta + mre) - mre * pv.norm();
    (pv.norm() <= 20.0 * errev.max(0.0), pv.norm())
}

fn jt_variable(
    p: &[Cx],
    h: &mut Vec<Cx>,
    s0: Cx,
) -> Option<Cx> {
    let mut s = s0;
    let mut b = false;
    let mut omp = 0.0;
    let mut relstp = 0.0_f64;
    for i in 1..=10 {
        let (ok, mp) = jt_converged(p, s);
        if ok {
            return Some(s);
        }
        if i != 1 {
            if !b && mp >= omp && relstp < 0.05 {
                // iteration is stalling on a cluster: perturb the shift
                b = true;
                let tp = relstp.max(f64::EPSILON);
                let r1 = tp.sqrt();
                let sp = s + s * Cx::new(r1, r1);
                let (qp, pv) = jt_quot(p, sp);
                for _ in 0..5 {
                    let (hn, _) = jt_next_h(&qp, pv, h, sp);
                    *h = hn;
                }
                omp = mp;
                continue;
            } else if mp * 0.1 > omp {
                return None;
            }
        }
        omp = mp;
        let (qp, pv) = jt_quot(p, s);
        let (hn, _) = jt_next_h(&qp, pv, h, s);
        *h = hn;
        let (t, tiny) = jt_calct(h, s, pv);
        if !tiny {
            relstp = t.norm() / s.norm().max(1e-300);
            s += t;
        }
        if !s.re.is_finite() || !s.im.is_finite() {
            return None;
        }
    }
    let (ok, _) = jt_converged(p, s);
    if ok { Some(s) } else { None }
}

fn jt_fixed(
    p: &[Cx],
    h: &mut Vec<Cx>,
    s: Cx,
    l2: usize,
) -> Option<Cx> {
    let (qp, pv) = jt_quot(p, s);
    let (mut t, _) = jt_calct(h, s, pv);
    let mut pasd = false;
    for j in 1..=l2 {
        let ot = t;
        let (hn, _) = jt_next_h(&qp, pv, h, s);
        *h = hn;
        let (tn, tiny) = jt_calct(h, s, pv);
        t = tn;
        let z = s + t;
        if !tiny && j != l2 {
            if (t - ot).norm() >= 0.5 * z.norm() {
                pasd = false;
            } else if !pasd {
                pasd = true;
            } else {
                return jt_variable(p, h, z);
            }
        }
    }
    jt_variable(p, h, s + t)
}

/// All complex roots of a complex polynomial by Jenkins-Traub.
///
/// All complex roots of a polynomial with complex coefficients
/// (`(re, im)` pairs, ascending order) by the three-stage Jenkins-Traub
/// algorithm (no-shift, fixed-shift and variable-shift stages with
/// shifts on a circle just inside the smallest root modulus), polished
/// by Newton iteration against the original polynomial.
///
/// Roots are found in order of increasing modulus and deflated forward,
/// which is the numerically stable direction. Roots at zero are
/// detected from vanishing low-order coefficients.
///
/// # Errors
/// [`RootError::Invalid`] for constant polynomials,
/// [`RootError::NoConvergence`] if the shift iteration fails.
pub fn polynomial_roots_jenkins_traub_complex(
    coeffs: &[(f64, f64)]
) -> Result<Vec<(f64, f64)>, RootError> {
    let mut asc: Vec<Cx> = coeffs.iter().map(|&(a, b)| Cx::new(a, b)).collect();
    while asc.last().is_some_and(|c| c.norm() == 0.0) {
        asc.pop();
    }
    if asc.len() < 2 || asc.iter().any(|c| !c.re.is_finite() || !c.im.is_finite()) {
        return Err(RootError::Invalid);
    }
    let orig: Vec<Cx> = asc.iter().rev().copied().collect(); // descending
    let mut roots: Vec<Cx> = Vec::new();
    // roots at the origin
    let mut lo = 0;
    while asc[lo].norm() == 0.0 {
        roots.push(Cx::new(0.0, 0.0));
        lo += 1;
    }
    let mut p: Vec<Cx> = asc[lo..].iter().rev().copied().collect();
    let cosr = (94.0_f64).to_radians().cos();
    let sinr = (94.0_f64).to_radians().sin();
    while p.len() > 2 {
        let n = p.len() - 1;
        let bnd = jt_lower_bound(&p);
        // H^(0) = P'
        let h0: Vec<Cx> = (0..n)
            .map(|i| p[i] * Cx::new((n - i) as f64 / n as f64, 0.0))
            .collect();
        let mut h = h0;
        // stage 1: no-shift
        for _ in 0..5 {
            let c0 = h[h.len() - 1];
            let pc = p[p.len() - 1];
            let mut hn = vec![Cx::new(0.0, 0.0); n];
            if c0.norm() > f64::EPSILON * 10.0 * pc.norm() {
                // (H - H(0)/P(0) P) / z
                let t = -c0 / pc;
                hn[0] = t * p[0];
                for j in 1..n {
                    hn[j] = h[j - 1] + t * p[j];
                }
            } else {
                hn[1..n].copy_from_slice(&h[..(n - 1)]);
            }
            h = hn;
        }
        let saved = h;
        let (mut xx, mut yy) = (0.5_f64.sqrt(), -(0.5_f64.sqrt()));
        let mut found: Option<Cx> = None;
        'outer: for _pass in 0..2 {
            for cnt2 in 1..=9 {
                let nx = cosr * xx - sinr * yy;
                yy = sinr * xx + cosr * yy;
                xx = nx;
                let s = Cx::new(bnd * xx, bnd * yy);
                let mut hh = saved.clone();
                if let Some(z) = jt_fixed(&p, &mut hh, s, 10 * cnt2) {
                    found = Some(z);
                    break 'outer;
                }
            }
        }
        let Some(z) = found else {
            return Err(RootError::NoConvergence);
        };
        roots.push(z);
        let (q, _) = jt_quot(&p, z);
        p = q;
    }
    if p.len() == 2 {
        roots.push(-p[1] / p[0]);
    }
    // polish against the original polynomial
    let dorig: Vec<Cx> = (0..orig.len() - 1)
        .map(|i| orig[i] * Cx::new((orig.len() - 1 - i) as f64, 0.0))
        .collect();
    for r in &mut roots {
        for _ in 0..3 {
            let v = jt_eval(&orig, *r);
            let d = jt_eval(&dorig, *r);
            if d.norm() == 0.0 {
                break;
            }
            let step = v / d;
            if step.norm() > 1e-6 * (1.0 + r.norm()) {
                break;
            }
            let cand = *r - step;
            if jt_eval(&orig, cand).norm() < v.norm() {
                *r = cand;
            } else {
                break;
            }
        }
    }
    Ok(roots.into_iter().map(|c| (c.re, c.im)).collect())
}

/// All complex roots of a real-coefficient polynomial (ascending order)
/// by the Jenkins-Traub algorithm; see
/// [`polynomial_roots_jenkins_traub_complex`].
///
/// # Errors
/// [`RootError::Invalid`] for constant polynomials,
/// [`RootError::NoConvergence`] if the shift iteration fails.
pub fn polynomial_roots_jenkins_traub(coeffs: &[f64]) -> Result<Vec<(f64, f64)>, RootError> {
    let c: Vec<(f64, f64)> = coeffs.iter().map(|&v| (v, 0.0)).collect();
    polynomial_roots_jenkins_traub_complex(&c)
}

// ------------------------------------------------------------------
// Multivariate homotopy continuation
// ------------------------------------------------------------------

/// A monomial `coef * x_0^e_0 * x_1^e_1 * ...` of a polynomial system.
#[derive(Debug, Clone, PartialEq)]
pub struct PolyTerm {
    /// Real coefficient.
    pub coef: f64,
    /// Exponent of each variable (one entry per variable).
    pub exps: Vec<u32>,
}

/// A tracked homotopy path.
#[derive(Debug, Clone, PartialEq)]
pub struct PathResult {
    /// The endpoint `(re, im)` per variable (meaningful when `finite`).
    pub x: Vec<(f64, f64)>,
    /// Max-norm of the residual of the target system at `x`.
    pub residual: f64,
    /// `true` when the path converged to a finite solution; `false` for
    /// paths diverging to infinity or failing to be tracked.
    pub finite: bool,
}

/// Checks the shared shape and total-degree limits before allocating any
/// start points. Nonnegative exponents and positive degrees can only add work.
pub(crate) fn total_degree_plan<'a>(
    variables: usize,
    equations: impl IntoIterator<Item = impl IntoIterator<Item = (f64, &'a [u32])>>,
    max_degree: u32,
    max_paths: u32,
) -> Result<(Vec<u32>, usize), RootError> {
    if variables == 0 || max_paths == 0 {
        return Err(RootError::Invalid);
    }
    let mut degrees = Vec::new();
    let mut paths = 1;
    for equation in equations {
        let limit = max_degree.min(max_paths / paths);
        let mut degree = 0;
        for (coefficient, exponents) in equation {
            if !coefficient.is_finite() || exponents.len() != variables {
                return Err(RootError::Invalid);
            }
            let order = exponents
                .iter()
                .try_fold(0_u32, |sum, &exponent| {
                    sum.checked_add(exponent).filter(|&next| next <= limit)
                })
                .ok_or(RootError::Invalid)?;
            degree = degree.max(order);
        }
        if degree == 0 {
            return Err(RootError::Invalid);
        }
        paths *= degree;
        degrees.push(degree);
    }
    if degrees.len() != variables {
        return Err(RootError::Invalid);
    }
    let paths = usize::try_from(paths).map_err(|_| RootError::Invalid)?;
    Ok((degrees, paths))
}

pub(super) fn total_degree_start(
    mut index: usize,
    degrees: &[u32],
) -> impl ExactSizeIterator<Item = Cx> + '_ {
    degrees.iter().map(move |&degree| {
        let digit = index % degree as usize;
        index /= degree as usize;
        Cx::from_polar(
            1.0,
            2.0 * std::f64::consts::PI * digit as f64 / f64::from(degree),
        )
    })
}

fn cpow(
    z: Cx,
    e: u32,
) -> Cx {
    let mut r = Cx::new(1.0, 0.0);
    for _ in 0..e {
        r *= z;
    }
    r
}

/// Evaluates a polynomial system and its Jacobian at a complex point.
fn eval_system(
    sys: &[Vec<PolyTerm>],
    x: &[Cx],
) -> (Vec<Cx>, Vec<Vec<Cx>>) {
    let n = x.len();
    let mut f = vec![Cx::new(0.0, 0.0); sys.len()];
    let mut j = vec![vec![Cx::new(0.0, 0.0); n]; sys.len()];
    for (i, eq) in sys.iter().enumerate() {
        for term in eq {
            let pw: Vec<Cx> = (0..n).map(|k| cpow(x[k], term.exps[k])).collect();
            let full: Cx = pw.iter().fold(Cx::new(1.0, 0.0), |a, &b| a * b);
            f[i] += full * term.coef;
            for k in 0..n {
                if term.exps[k] > 0 {
                    let mut d = Cx::new(term.coef * f64::from(term.exps[k]), 0.0);
                    for m in 0..n {
                        d *= if m == k {
                            cpow(x[m], term.exps[m] - 1)
                        } else {
                            pw[m]
                        };
                    }
                    j[i][k] += d;
                }
            }
        }
    }
    (f, j)
}

/// Solves the complex linear system `A x = b` by Gaussian elimination
/// with partial pivoting; `None` if (numerically) singular.
fn csolve(
    mut a: Vec<Vec<Cx>>,
    mut b: Vec<Cx>,
) -> Option<Vec<Cx>> {
    let n = b.len();
    for k in 0..n {
        let mut p = k;
        for i in k + 1..n {
            if a[i][k].norm() > a[p][k].norm() {
                p = i;
            }
        }
        if a[p][k].norm() < 1e-300 {
            return None;
        }
        a.swap(k, p);
        b.swap(k, p);
        for i in k + 1..n {
            let m = a[i][k] / a[k][k];
            if m.norm() != 0.0 {
                for c in k..n {
                    let v = a[k][c];
                    a[i][c] -= m * v;
                }
                let bk = b[k];
                b[i] -= m * bk;
            }
        }
    }
    let mut x = vec![Cx::new(0.0, 0.0); n];
    for i in (0..n).rev() {
        let mut s = b[i];
        for c in i + 1..n {
            s -= a[i][c] * x[c];
        }
        x[i] = s / a[i][i];
    }
    if x.iter().any(|v| !v.re.is_finite() || !v.im.is_finite()) {
        None
    } else {
        Some(x)
    }
}

/// `H(x, t) = (1-t) gamma g(x) + t f(x)` with `g_i = x_i^{d_i} - 1`:
/// returns `(H, dH/dx, dH/dt)`.
fn homotopy_h(
    sys: &[Vec<PolyTerm>],
    deg: &[u32],
    gamma: Cx,
    x: &[Cx],
    t: f64,
) -> (Vec<Cx>, Vec<Vec<Cx>>, Vec<Cx>) {
    let n = x.len();
    let (fv, fj) = eval_system(sys, x);
    let mut h = vec![Cx::new(0.0, 0.0); n];
    let mut hx = vec![vec![Cx::new(0.0, 0.0); n]; n];
    let mut ht = vec![Cx::new(0.0, 0.0); n];
    for i in 0..n {
        let g = cpow(x[i], deg[i]) - 1.0;
        let dg = if deg[i] == 0 {
            Cx::new(0.0, 0.0)
        } else {
            cpow(x[i], deg[i] - 1) * f64::from(deg[i])
        };
        h[i] = gamma * g * (1.0 - t) + fv[i] * t;
        ht[i] = fv[i] - gamma * g;
        for k in 0..n {
            hx[i][k] = fj[i][k] * t;
        }
        hx[i][i] += gamma * dg * (1.0 - t);
    }
    (h, hx, ht)
}

fn path_tangent(
    sys: &[Vec<PolyTerm>],
    deg: &[u32],
    gamma: Cx,
    x: &[Cx],
    t: f64,
) -> Option<Vec<Cx>> {
    let (_, hx, ht) = homotopy_h(sys, deg, gamma, x, t);
    let rhs: Vec<Cx> = ht.iter().map(|v| -*v).collect();
    csolve(hx, rhs)
}

fn max_norm(v: &[Cx]) -> f64 {
    v.iter().map(|c| c.norm()).fold(0.0, f64::max)
}

fn track_path(
    sys: &[Vec<PolyTerm>],
    deg: &[u32],
    gamma: Cx,
    start: &[Cx],
) -> PathResult {
    let n = start.len();
    let mut x = start.to_vec();
    let mut t = 0.0_f64;
    let mut dt = 0.01_f64;
    let fail = |x: &[Cx]| {
        PathResult {
            x: x.iter().map(|c| (c.re, c.im)).collect(),
            residual: f64::INFINITY,
            finite: false,
        }
    };
    let mut guard = 0usize;
    while t < 1.0 {
        guard += 1;
        if guard > 200_000 {
            return fail(&x);
        }
        let step = dt.min(1.0 - t);
        // RK4 predictor on dx/dt = -H_x^{-1} H_t
        let rk = || -> Option<Vec<Cx>> {
            let k1 = path_tangent(sys, deg, gamma, &x, t)?;
            let xa: Vec<Cx> = (0..n).map(|i| x[i] + k1[i] * (0.5 * step)).collect();
            let k2 = path_tangent(sys, deg, gamma, &xa, t + 0.5 * step)?;
            let xb: Vec<Cx> = (0..n).map(|i| x[i] + k2[i] * (0.5 * step)).collect();
            let k3 = path_tangent(sys, deg, gamma, &xb, t + 0.5 * step)?;
            let xc: Vec<Cx> = (0..n).map(|i| x[i] + k3[i] * step).collect();
            let k4 = path_tangent(sys, deg, gamma, &xc, t + step)?;
            Some(
                (0..n)
                    .map(|i| x[i] + (k1[i] + k2[i] * 2.0 + k3[i] * 2.0 + k4[i]) * (step / 6.0))
                    .collect(),
            )
        };
        let tn = if step >= 1.0 - t {
            1.0
        } else {
            t + step
        };
        let mut ok = false;
        let mut xn = x.clone();
        if let Some(pred) = rk() {
            xn = pred;
            let mut prev = f64::INFINITY;
            for it in 0..4 {
                let (h, hx, _) = homotopy_h(sys, deg, gamma, &xn, tn);
                let Some(dx) = csolve(hx, h) else { break };
                for i in 0..n {
                    xn[i] -= dx[i];
                }
                let dn = max_norm(&dx);
                if dn < 1e-12 * (1.0 + max_norm(&xn)) {
                    ok = true;
                    break;
                }
                if it > 0 && dn > 0.5 * prev {
                    break;
                }
                prev = dn;
            }
        }
        let jump = (0..n).map(|i| (xn[i] - x[i]).norm()).fold(0.0, f64::max);
        if ok
            && jump <= 0.25 * (1.0 + max_norm(&x))
            && xn.iter().all(|c| c.re.is_finite() && c.im.is_finite())
        {
            x = xn;
            t = tn;
            dt = (dt * 1.8).min(0.1);
            if max_norm(&x) > 1e9 {
                return fail(&x);
            }
        } else {
            dt *= 0.5;
            if dt < 1e-13 {
                // Accept a near-singular endpoint if the path is already close to t = 1.
                if t > 1.0 - 1e-4 && max_norm(&x) < 1e7 {
                    break;
                }
                return fail(&x);
            }
        }
    }
    // Newton polish on the target system.
    for _ in 0..8 {
        let (fv, fj) = eval_system(sys, &x);
        let Some(dx) = csolve(fj, fv) else { break };
        let nrm = max_norm(&dx);
        if nrm > 1e-3 * (1.0 + max_norm(&x)) {
            break;
        }
        for i in 0..n {
            x[i] -= dx[i];
        }
        if nrm < 1e-15 * (1.0 + max_norm(&x)) {
            break;
        }
    }
    let (fv, _) = eval_system(sys, &x);
    let res = max_norm(&fv);
    let scale = 1.0 + max_norm(&x).powi(deg.iter().copied().max().unwrap_or(1) as i32);
    PathResult {
        x: x.iter().map(|c| (c.re, c.im)).collect(),
        residual: res,
        finite: res.is_finite() && res < 1e-7 * scale && max_norm(&x) < 1e7,
    }
}

/// Solves a square polynomial system by total-degree homotopy
/// continuation with the default (fixed, generic) `gamma`; see
/// [`homotopy_system_with_gamma`].
///
/// # Errors
/// [`RootError::Invalid`] for a non-square or malformed system.
pub fn homotopy_system(system: &[Vec<PolyTerm>]) -> Result<Vec<PathResult>, RootError> {
    let gamma = Cx::from_polar(1.0, 0.9132);
    homotopy_system_with_gamma(system, (gamma.re, gamma.im))
}

/// Total-degree homotopy continuation for a square polynomial system
/// `f_i(x_1..x_n) = 0` (`system[i]` lists the terms of `f_i`).
///
/// The start system is `g_i = x_i^{d_i} - 1` with `d_i` the total degree
/// of `f_i`; its `prod d_i` solutions are tracked along
/// `H(x, t) = (1-t) gamma g(x) + t f(x)` from `t = 0` to `t = 1` with an
/// RK4 predictor, a Newton corrector and adaptive step control. The
/// complex constant `gamma` (the "gamma trick") makes the paths
/// non-crossing with probability one. One [`PathResult`] is returned per
/// start solution; paths diverging to infinity are marked
/// `finite == false`.
///
/// # Errors
/// [`RootError::Invalid`] for a non-square or malformed system, a zero
/// or nonfinite gamma, or more than 200 000 total-degree paths.
pub fn homotopy_system_with_gamma(
    system: &[Vec<PolyTerm>],
    gamma: (f64, f64),
) -> Result<Vec<PathResult>, RootError> {
    const MAX_PATHS: u32 = 200_000;
    let (re, im) = gamma;
    if !re.is_finite() || !im.is_finite() || re == 0.0 && im == 0.0 {
        return Err(RootError::Invalid);
    }
    let equations = system
        .iter()
        .map(|eq| eq.iter().map(|t| (t.coef, t.exps.as_slice())));
    let (degrees, total) = total_degree_plan(system.len(), equations, MAX_PATHS, MAX_PATHS)?;
    let gamma = Cx::new(re, im);
    // Each path has independent work. The indexed map preserves start order.
    Ok(super::par::map_indexed(total, 4, |index| {
        let start: Vec<_> = total_degree_start(index, &degrees).collect();
        track_path(system, &degrees, gamma, &start)
    }))
}

/// A root of `f` near `guess`, by Newton's method with a bisection fallback.
///
/// If no sign change is found, a local minimum of the residual magnitude can
/// identify a touching root. A callback that rounds residuals to zero limits
/// positional accuracy. Positive offsets below the local resolution can be
/// indistinguishable from a touching root.
///
/// # Errors
///
/// [`RootError::Invalid`] for a non-finite guess or a non-finite value inside a bracket.
/// [`RootError::NoConvergence`] when no sign change or resolved touching
/// root is found.
pub fn root_near<F>(
    f: &mut F,
    guess: f64,
) -> Result<f64, RootError>
where
    F: FnMut(f64) -> f64,
{
    if !guess.is_finite() {
        return Err(RootError::Invalid);
    }
    let mut x = guess;
    for _ in 0..100 {
        let value = f(x);
        if !value.is_finite() {
            break;
        }
        if value == 0.0 {
            return Ok(x);
        }
        let finite_sample = &mut |point: f64| {
            if point.is_finite() {
                f(point)
            } else {
                f64::NAN
            }
        };
        let slope = crate::kernels::calculus::richardson_derivative(finite_sample, x);
        if !slope.is_finite() || slope.abs() < 1e-14 {
            break;
        }
        let next = x - value / slope;
        if !next.is_finite() {
            break;
        }
        if (next - x).abs() <= 1e-14 * x.abs().max(1.0) {
            return Ok(next);
        }
        x = next;
    }
    // Newton stalled: look for a sign change around the guess.
    let mut width = 1.0;
    for _ in 0..60 {
        let (low, high) = (guess - width, guess + width);
        let low_value = f(low);
        let high_value = f(high);
        if low_value.is_finite() && high_value.is_finite() {
            if low_value == 0.0 {
                return Ok(low);
            }
            if high_value == 0.0 {
                return Ok(high);
            }
            if low_value.is_sign_negative() != high_value.is_sign_negative() {
                return crate::kernels::solve::bisect_sampled(
                    f,
                    (low, high),
                    low_value.is_sign_negative(),
                    200,
                    |value, width, middle| value == 0.0 || width <= 1e-15 * middle.abs().max(1.0),
                )
                .ok_or(RootError::Invalid);
            }
        }
        width *= 2.0;
        if width > 1e9 {
            break;
        }
    }
    // No sign change: look for a touching root, where f never crosses zero.
    for scale in [1.0, 10.0, 100.0, 1_000.0, 10_000.0] {
        if let Some(candidate) = touching_root(f, guess - scale, guess + scale) {
            return Ok(candidate);
        }
    }
    Err(RootError::NoConvergence)
}

const GOLDEN_POSITION_TOLERANCE: f64 = 1e-15;

fn touching_root(
    f: &mut impl FnMut(f64) -> f64,
    low: f64,
    high: f64,
) -> Option<f64> {
    if low >= high {
        return None;
    }
    // Magnitudes give the same minimiser as squares without the scale limits
    // of a squared residual.
    let candidate = golden_minimum(
        &mut |x| {
            let value = f(x).abs();
            if value.is_finite() {
                value
            } else {
                f64::INFINITY
            }
        },
        low,
        high,
    );
    let residual = f(candidate).abs();
    if residual == 0.0 {
        return Some(candidate);
    }
    if !residual.is_finite() {
        return None;
    }
    let position_scale = candidate.abs().max(1.0);
    let resolution = GOLDEN_POSITION_TOLERANCE * position_scale;
    let room = (candidate - low).min(high - candidate);
    let probe = (f64::EPSILON.sqrt() * position_scale).min(0.5 * room);
    if probe < 32.0 * resolution {
        return None;
    }
    let left = candidate - probe;
    let right = candidate + probe;
    let left_value = f(left).abs();
    let right_value = f(right).abs();
    if !left_value.is_finite() || !right_value.is_finite() {
        return None;
    }
    // A double root's residual grows quadratically with distance. Compare
    // with both flanks at a scale that resolves the remaining position error.
    let ratio = residual / left_value.min(right_value);
    let radius = (candidate - left).min(right - candidate);
    (ratio <= (4.0 * resolution / radius).powi(2)).then_some(candidate)
}

/// The minimum of a unimodal function on `[low, high]`, by golden-section
/// search.
fn golden_minimum<F>(
    f: &mut F,
    low: f64,
    high: f64,
) -> f64
where
    F: FnMut(f64) -> f64,
{
    const RATIO: f64 = 0.618_033_988_749_894_9;
    let mut low = low;
    let mut high = high;
    let mut left = high - RATIO * (high - low);
    let mut right = low + RATIO * (high - low);
    let mut left_value = f(left);
    let mut right_value = f(right);
    // Reserve two evaluations for validating a nonzero minimum's flanks.
    for _ in 0..198 {
        if (high - low).abs() <= GOLDEN_POSITION_TOLERANCE * high.abs().max(1.0) {
            break;
        }
        if left_value < right_value {
            high = right;
            right = left;
            right_value = left_value;
            left = high - RATIO * (high - low);
            left_value = f(left);
        } else {
            low = left;
            left = right;
            left_value = right_value;
            right = low + RATIO * (high - low);
            right_value = f(right);
        }
    }
    f64::midpoint(low, high)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn halley_rejects_stationary_non_root_and_pole() {
        // Issue #399: f'(0) == 0, f(0) == -2 must not return Ok(0.0).
        let err = halley(|x| x * x - 2.0, |x| 2.0 * x, |_| 2.0, 0.0, 1e-12, 100);
        assert_eq!(err, Err(RootError::Singular));

        let err_no_root = halley(|x| x * x + 1.0, |x| 2.0 * x, |_| 2.0, 0.0, 1e-12, 100);
        assert_eq!(err_no_root, Err(RootError::Singular));

        // Near-stationary point must also not accept a tiny step with huge residual.
        let near = halley(|x| x * x - 2.0, |x| 2.0 * x, |_| 2.0, 1e-20, 1e-12, 100);
        if let Ok(r) = near {
            assert!((r * r - 2.0).abs() < 1e-10, "unexpected root {r}");
        }

        // Valid starting point still converges cleanly.
        let ok = halley(|x| x * x - 2.0, |x| 2.0 * x, |_| 2.0, 1.5, 1e-12, 100).unwrap();
        assert!((ok - std::f64::consts::SQRT_2).abs() < 1e-12);
    }

    #[test]
    fn companion_recovers_ill_conditioned_small_root() {
        // Issue #418: x^2 + 10^8 x + 1 has roots -10^-8 and -10^8.
        let mut roots = polynomial_roots_companion(&[1.0, 1e8, 1.0]).unwrap();
        roots.sort_by(|a, b| a.0.total_cmp(&b.0));
        assert_eq!(roots.len(), 2);
        assert!((roots[0].0 + 1e8).abs() < 1.0, "large root {:?}", roots[0]);
        assert!(
            (roots[1].0 + 1e-8).abs() < 1e-14,
            "small root {:?}",
            roots[1]
        );
        assert!(roots[1].1.abs() < 1e-14);
    }
}
