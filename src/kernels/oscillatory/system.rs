//! Adaptive Levin integration for coupled complex oscillators.
//!
//! Let `d(x) y'(x) = A(x) y(x)` for a known column vector `y`. On each panel
//! `x = c + h t` of half-width `h > 0`, approximate a vector primitive `p`.
//! For any differentiable `p`, with the **ordinary transpose** throughout,
//!
//! ```text
//! G(t) = h A(x)/d(x)
//! r(t) = f(x) - dp/dt - G(t)^T p(t)
//! ∫ f(x)^T y(x) dx = h [p(t)^T y(x)]_{-1}^{1} + h ∫ r(t)^T y(x) dt.
//! ```
//!
//! Neither the operator nor the endpoint functional divides by an eigenvalue
//! of `A`. Frequencies can vanish. Zeros of `d` must be panel boundaries.
//! All collocation and defect samples are strictly interior. A bounded,
//! continuous oscillator with a regular singular endpoint can therefore be
//! used directly, as in [`levin_bessel_j01`].
//!
//! ## Discretization
//!
//! Use a constant and primitives of Chebyshev polynomials as trial functions.
//! Differentiation maps each nonconstant basis function to a single bounded
//! mode. First balance the oscillator components with a panel-local real
//! diagonal `S` drawn from their sampled maxima. The change of coordinates
//! `(y, G, f) → (S⁻¹ y, S⁻¹ G S, S f)` preserves the integral. Keeping
//! the largest weighted forcing as two factors avoids overflow or underflow
//! when a very small state multiplies a very large amplitude or vice versa.
//!
//! At `2m` Chebyshev roots fit `m` coefficients per component in
//! weighted least squares. Scale each equation by the largest of one and
//! the absolute real and imaginary parts of its generator entries. Use a
//! truncated complex SVD to discard barely resolved homogeneous solutions.
//! The SVD uses a Hermitian projection even though the ODE uses a transpose.
//! Each additional right hand side uses the same singular vectors.
//!
//! ## Error and adaptation
//!
//! Estimate `h ∫ Σ_j |r_j| |y_j| dt` on a separate Gauss–Legendre grid,
//! adding a floating point allowance for endpoint cancellation. The exact
//! integral of the envelope bounds the absolute defect by the triangle
//! inequality. **Its sampled estimate is heuristic**. It cannot certify
//! unresolved spikes, aliasing, inaccurate oscillator values or inconsistent
//! differential equations. Split at known singularities and sharp transitions.
//!
//! The largest local error is bisected first. In a batch, use the maximum
//! over channels on each panel, sum these maxima across the active mesh,
//! and compare with `max(abs_tol, rel_tol * max_j |I_j|)`. This is a joint
//! infinity-norm target. Scale very different channels before batching to
//! control their relative errors individually. For `n = m * dimension` and
//! `k` amplitudes the cost per panel is `O(n³ + k n²)` with `O(n² + k n)`
//! local storage. The heap retains only the endpoints and estimates.

use std::cmp::Ordering;
use std::collections::BinaryHeap;
use std::rc::Rc;

use num_complex::Complex64;

use super::Interval;
use super::Oscillatory;
use super::gauss_legendre_rule;
use super::scale_product;
use crate::cancellation;
use crate::kernels::dd::Cdd;
use crate::kernels::dd::Dd;
use crate::kernels::exact_eq;
use crate::kernels::reuse::global_pool;
use crate::kernels::special::bessel_j0;
use crate::kernels::special::bessel_j1;

/// Accuracy and work controls for adaptive coupled Levin collocation.
#[derive(Clone, Copy, Debug)]
pub struct LevinSystemOptions {
    /// Nonnegative absolute tolerance. At least one tolerance must be positive.
    pub abs_tol: f64,
    /// Nonnegative relative tolerance on the largest integral modulus.
    pub rel_tol: f64,
    /// Polynomial coefficients per component, at least three.
    pub modes: usize,
    /// Discard singular values at or below this fraction of the largest,
    /// with a floor of `row_count * f64::EPSILON`. Must be in `[0, 1)`.
    pub rank_tolerance: f64,
    /// Maximum simultaneously active panels, including the initial partition.
    pub max_panels: usize,
    /// Maximum complex entries in any one collocation or right-hand-side
    /// matrix. Several such matrices and SVD scratch may be live at once.
    pub max_matrix_entries: usize,
}

impl Default for LevinSystemOptions {
    fn default() -> Self {
        Self {
            abs_tol: 1e-10,
            rel_tol: 1e-10,
            modes: 16,
            rank_tolerance: 1e-10,
            max_panels: 4096,
            max_matrix_entries: 1 << 20,
        }
    }
}

/// A converged estimate together with the adaptive solver's work and rank.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LevinReport<T> {
    /// One complex integral, or an array in the order of the input channels.
    pub estimate: T,
    /// Sum over leaves of the maximum estimated error over channels.
    pub joint_error: f64,
    /// Number of panels in the final partition.
    pub panels: usize,
    /// All factorizations, including those on panels later bisected.
    pub factorizations: usize,
    /// Number of columns per collocation matrix.
    pub columns: usize,
    /// Smallest retained rank across all factorizations, zero on an empty interval.
    pub minimum_rank: usize,
    /// Number of factorizations with at least one discarded singular direction.
    pub truncated_factorizations: usize,
}

impl<T> LevinReport<T> {
    fn map<U>(
        self,
        convert: impl FnOnce(T) -> U,
    ) -> LevinReport<U> {
        LevinReport {
            estimate: convert(self.estimate),
            joint_error: self.joint_error,
            panels: self.panels,
            factorizations: self.factorizations,
            columns: self.columns,
            minimum_rank: self.minimum_rank,
            truncated_factorizations: self.truncated_factorizations,
        }
    }
}

/// Integrate `f(x)^T y(x)` from `bounds[0]` to `bounds[1]`.
///
/// `oscillator(x)` returns `y(x)`, and `generator(x)` returns `(d, A)` for
/// `d y' = A y` with real `d` and a complex matrix indexed as `A[row][column]`.
/// No complex conjugation is applied to `f`. The caller must supply consistent
/// functions and finite, continuous oscillator values including at endpoints.
/// The amplitude and generator are only sampled in panel interiors.
///
/// Supply interior zeros of `d` and other known subdivision points in
/// strictly increasing order in `breakpoints`, even for reversed bounds.
/// An empty interval with no breakpoints integrates to zero without sampling.
///
/// # Errors
/// Invalid inputs, nonfinite or unrepresentable samples or results,
/// interior denominator zeros encountered by sampling, cancellation,
/// unresolved panels at floating-point resolution, failed SVD or exhausted
/// work limits.
pub fn levin_system<const N: usize>(
    amplitude: &dyn Fn(f64) -> [Complex64; N],
    oscillator: &dyn Fn(f64) -> [Complex64; N],
    generator: &dyn Fn(f64) -> (f64, [[Complex64; N]; N]),
    bounds: [f64; 2],
    breakpoints: &[f64],
    options: LevinSystemOptions,
) -> Result<LevinReport<Oscillatory>, String> {
    levin_system_batch(
        &|x| [amplitude(x)],
        oscillator,
        generator,
        bounds,
        breakpoints,
        options,
    )
    .map(|report| report.map(|[one]| one))
}

/// Integrate `K` amplitudes sharing a single oscillator, mesh and panel SVD.
///
/// Each row of the amplitude array is a separate `N`-component forcing.
/// See [`levin_system`] for callback and breakpoint conventions. Both
/// dimensions must be positive.
///
/// ```
/// use num_complex::Complex64 as C;
/// use rssn::kernels::oscillatory::levin_system_batch;
///
/// // Two Fourier moments with one differential operator.
/// let w = 1000.0;
/// let result = levin_system_batch(
///     &|x| [[C::ONE], [C::new(x, 0.0)]],
///     &|x| [C::from_polar(1.0, w * x)],
///     &|_| (1.0, [[C::new(0.0, w)]]),
///     [0.0, 1.0],
///     &[],
///     Default::default(),
/// )?;
/// let [constant, linear] = result.estimate;
/// assert!((constant.re - w.sin() / w).abs() < 1e-10);
/// assert!((linear.im - (w.sin() / w - w.cos()) / w).abs() < 1e-10);
/// # Ok::<(), String>(())
/// ```
///
/// # Errors
/// As for [`levin_system`]. A failure in any channel fails the batch.
pub fn levin_system_batch<const N: usize, const K: usize>(
    amplitudes: &dyn Fn(f64) -> [[Complex64; N]; K],
    oscillator: &dyn Fn(f64) -> [Complex64; N],
    generator: &dyn Fn(f64) -> (f64, [[Complex64; N]; N]),
    bounds: [f64; 2],
    breakpoints: &[f64],
    options: LevinSystemOptions,
) -> Result<LevinReport<[Oscillatory; K]>, String> {
    let problem = Problem {
        dimension: N,
        channels: K,
        amplitudes: &|x, output| output.copy_from_slice(amplitudes(x).as_flattened()),
        oscillator: &|x| Rc::from(oscillator(x).as_slice()),
        generator: &|x, output| {
            let (denominator, matrix) = generator(x);
            output.copy_from_slice(matrix.as_flattened());
            denominator
        },
    };
    integrate(&problem, bounds, breakpoints, options)
        .map(|report| report.map(|values| std::array::from_fn(|i| values[i])))
}

/// Integrate `amplitude(x) exp(i angle(x))` across stationary points.
///
/// `phase` returns `[angle, angle_derivative]` in radians with any frequency
/// already included. The derivative may change sign or vanish identically.
///
/// ```
/// use num_complex::Complex64;
/// use rssn::kernels::oscillatory::levin_stationary;
///
/// let result = levin_stationary(
///     &|_| Complex64::ONE,
///     &|x| [400.0 * x * x, 800.0 * x],
///     [-1.0, 1.0],
///     Default::default(),
/// )?;
/// assert!(result.joint_error <= 1e-10);
/// # Ok::<(), String>(())
/// ```
///
/// # Errors
/// As for [`levin_system`]. All sampled angles must be finite.
pub fn levin_stationary(
    amplitude: &dyn Fn(f64) -> Complex64,
    phase: &dyn Fn(f64) -> [f64; 2],
    bounds: [f64; 2],
    options: LevinSystemOptions,
) -> Result<LevinReport<Oscillatory>, String> {
    levin_system(
        &|x| [amplitude(x)],
        &|x| [Complex64::from_polar(1.0, phase(x)[0])],
        &|x| {
            let [angle, slope] = phase(x);
            let slope = if angle.is_finite() {
                slope
            } else {
                f64::NAN
            };
            (1.0, [[Complex64::new(0.0, slope)]])
        },
        bounds,
        &[],
        options,
    )
}

/// Integrate `a(x) J₀(w x) + b(x) J₁(w x)` with `amplitude(x) = [a, b]`.
///
/// The coupled oscillator satisfies
/// `x y' = [[0, -w x], [w x, -1]] y`. The regular singular point at zero
/// is inserted into the mesh if interior. No singular matrix or derivative
/// is evaluated there. The Bessel kernels' accuracy limits the attainable
/// accuracy independently of the collocation error.
///
/// # Errors
/// As for [`levin_system`], including nonfinite frequency or arguments.
pub fn levin_bessel_j01(
    amplitude: &dyn Fn(f64) -> [Complex64; 2],
    frequency: f64,
    bounds: [f64; 2],
    options: LevinSystemOptions,
) -> Result<LevinReport<Oscillatory>, String> {
    if !frequency.is_finite() {
        return Err("Bessel Levin requires finite frequency".into());
    }
    let [a, b] = bounds;
    let breaks: &[f64] = if a.min(b) < 0.0 && a.max(b) > 0.0 {
        &[0.0]
    } else {
        &[]
    };
    levin_system(
        amplitude,
        &|x| {
            let z = frequency * x;
            if z.is_finite() {
                [Complex64::from(bessel_j0(z)), Complex64::from(bessel_j1(z))]
            } else {
                [Complex64::new(f64::NAN, 0.0); 2]
            }
        },
        &|x| {
            let z = Complex64::from(frequency * x);
            (x, [[Complex64::ZERO, -z], [z, -Complex64::ONE]])
        },
        bounds,
        breaks,
        options,
    )
}

// Keep the dense solve independent of the public array dimensions.
struct Problem<'a> {
    dimension: usize,
    channels: usize,
    amplitudes: &'a dyn Fn(f64, &mut [Complex64]),
    oscillator: &'a dyn Fn(f64) -> Rc<[Complex64]>,
    generator: &'a dyn Fn(f64, &mut [Complex64]) -> f64,
}

impl Problem<'_> {
    fn validate(
        &self,
        bounds: [f64; 2],
        breaks: &[f64],
        options: LevinSystemOptions,
    ) -> Result<usize, String> {
        let [a, b] = bounds;
        if !a.is_finite() || !b.is_finite() {
            return Err("Levin endpoints must be finite".into());
        }
        let mut previous = a.min(b);
        for &x in breaks {
            if !(previous < x && x < a.max(b)) {
                return Err("Levin breakpoints must increase strictly inside the interval".into());
            }
            previous = x;
        }
        if self.dimension == 0 || self.channels == 0 || options.modes < 3 {
            return Err(
                "Levin requires nonempty vectors and batches and at least three modes".into(),
            );
        }
        if !options.abs_tol.is_finite()
            || !options.rel_tol.is_finite()
            || options.abs_tol < 0.0
            || options.rel_tol < 0.0
            || options.abs_tol.max(options.rel_tol) == 0.0
            || !(0.0..1.0).contains(&options.rank_tolerance)
        {
            return Err("Levin requires nonnegative finite tolerances, a positive error target and rank tolerance in [0, 1)".into());
        }
        if breaks.len() >= options.max_panels {
            return Err("Levin initial partition exceeds max_panels".into());
        }
        let columns = self
            .dimension
            .checked_mul(options.modes)
            .ok_or("Levin size overflow")?;
        let limit = options
            .max_matrix_entries
            .min(isize::MAX as usize / size_of::<Complex64>());
        if columns
            .checked_mul(2)
            .and_then(|rows| rows.checked_mul(columns.max(self.channels)))
            .is_none_or(|entries| entries > limit)
        {
            return Err(format!("Levin dense matrix exceeds {limit} entries"));
        }
        Ok(columns)
    }

    fn state(
        &self,
        x: f64,
    ) -> Result<Rc<[Complex64]>, String> {
        let y = (self.oscillator)(x);
        if y.iter().all(|z| z.is_finite()) {
            Ok(y)
        } else {
            Err(format!("Levin oscillator is not finite at {x:e}"))
        }
    }

    fn sample(
        &self,
        x: f64,
    ) -> Result<Sample, String> {
        let mut g = vec![Complex64::ZERO; self.dimension * self.dimension];
        let d = (self.generator)(x, &mut g);
        if !d.is_finite() || d == 0.0 {
            return Err(format!(
                "Levin generator denominator is zero or nonfinite at {x:e}; partition at singularities"
            ));
        }
        if g.iter().any(|z| !z.is_finite()) {
            return Err(format!("Levin generator is not finite at {x:e}"));
        }
        let mut f = vec![Complex64::ZERO; self.channels * self.dimension];
        (self.amplitudes)(x, &mut f);
        if f.iter().any(|z| !z.is_finite()) {
            return Err(format!("Levin amplitude is not finite at {x:e}"));
        }
        Ok(Sample { d, g, f })
    }
}

struct Sample {
    d: f64,
    g: Vec<Complex64>,
    f: Vec<Complex64>,
}

struct Scaling {
    state: Vec<f64>,
    factors: Vec<[f64; 3]>,
}

impl Scaling {
    fn new(
        ends: &[Endpoint; 2],
        half: f64,
        samples: &[Sample],
        probes: &[Probe<'_>],
    ) -> Self {
        let dim = ends[0].y.len();
        let mut state = vec![0.0_f64; dim];
        for y in ends
            .iter()
            .map(|edge| &edge.y)
            .chain(probes.iter().map(|probe| &probe.y))
        {
            for (s, &z) in state.iter_mut().zip(y.iter()) {
                *s = (*s).max(component_scale(z));
            }
        }
        for s in &mut state {
            if *s == 0.0 {
                *s = 1.0;
            }
        }
        let mut maxima = vec![0.0_f64; samples[0].f.len()];
        for sample in samples
            .iter()
            .chain(probes.iter().map(|probe| &probe.sample))
        {
            for (m, &z) in maxima.iter_mut().zip(&sample.f) {
                *m = (*m).max(component_scale(z));
            }
        }
        let factors = maxima
            .chunks_exact(dim)
            .map(|forcing| {
                // Logs compare scales only. The actual factors are kept exact.
                let mut largest = f64::NEG_INFINITY;
                let mut factors = [half, 1.0, 1.0];
                for (&f, &y) in forcing.iter().zip(&state) {
                    if f > 0.0 {
                        let exponent = f.log2() + y.log2();
                        if exponent > largest {
                            largest = exponent;
                            factors = [half, f, y];
                        }
                    }
                }
                factors
            })
            .collect();
        Self { state, factors }
    }

    fn apply(
        &self,
        sample: &mut Sample,
    ) -> Result<(), String> {
        let dim = self.state.len();
        let half = self.factors[0][0];
        let d = sample.d;
        for (i, row) in sample.g.chunks_exact_mut(dim).enumerate() {
            for (z, &s) in row.iter_mut().zip(&self.state) {
                let scale = |v| {
                    scale_product(v, &[half, s], &[d.abs(), self.state[i]])
                        .map(|scaled| scaled * d.signum())
                        .map_err(|_| "Levin balanced generator is not representable")
                };
                *z = Complex64::new(scale(z.re)?, scale(z.im)?);
            }
        }
        for (rhs, &[_, f, y]) in sample.f.chunks_exact_mut(dim).zip(&self.factors) {
            for (z, &s) in rhs.iter_mut().zip(&self.state) {
                let scale = |v| {
                    scale_product(v, &[s], &[f, y])
                        .map_err(|_| "Levin balanced forcing is not representable")
                };
                let normalized = Complex64::new(scale(z.re)?, scale(z.im)?);
                if component_scale(*z) > 0.0 && component_scale(normalized) == 0.0 {
                    return Err("Levin balanced forcing underflow".into());
                }
                *z = normalized;
            }
        }
        Ok(())
    }
}

struct Basis {
    t: f64,
    values: Vec<f64>,
    derivatives: Vec<f64>,
}

impl Basis {
    // B_0 = 1, B_1 = t, B_2 = T_2/4, and for k >= 3
    // B_k = (T_k/k - T_{k-2}/(k-2))/2. Thus B'_k = T_{k-1} for k > 0.
    fn new(
        t: f64,
        modes: usize,
    ) -> Self {
        let mut values = vec![0.0; modes];
        let mut derivatives = vec![0.0; modes];
        values[0] = 1.0;
        values[1] = t;
        derivatives[1] = 1.0;
        for k in 2..modes {
            values[k] = 2.0 * t * values[k - 1] - values[k - 2];
            derivatives[k] = values[k - 1];
        }
        for k in (3..modes).rev() {
            values[k] = 0.5 * (values[k] / k as f64 - values[k - 2] / (k - 2) as f64);
        }
        values[2] *= 0.25;
        Self {
            t,
            values,
            derivatives,
        }
    }

    fn evaluate(
        &self,
        coefficients: &[Complex64],
    ) -> (Complex64, Complex64) {
        let mut value = Complex64::ZERO;
        let mut derivative = Complex64::ZERO;
        for (k, &c) in coefficients.iter().enumerate() {
            value += c * self.values[k];
            derivative += c * self.derivatives[k];
        }
        (value, derivative)
    }
}

struct Grid {
    fit: Vec<Basis>,
    probes: Vec<(Basis, f64)>,
    ends: [Basis; 2],
}

impl Grid {
    fn new(modes: usize) -> Self {
        let basis = |t| Basis::new(t, modes);
        let fit = global_pool()
            .chebyshev_nodes(2 * modes)
            .iter()
            .copied()
            .map(basis)
            .collect();
        let (points, weights) = gauss_legendre_rule(modes + 1);
        let probes = points.into_iter().map(basis).zip(weights).collect();
        Self {
            fit,
            probes,
            ends: [basis(-1.0), basis(1.0)],
        }
    }
}

struct Solution {
    rank: usize,
    coefficients: Vec<Complex64>,
}

fn solve(
    grid: &Grid,
    samples: &[Sample],
    dim: usize,
    channels: usize,
    options: LevinSystemOptions,
) -> Result<Solution, String> {
    let n = dim * options.modes;
    let rows = 2 * n;
    let mut operator = faer::Mat::<Complex64>::zeros(rows, n);
    let mut forcing = vec![Complex64::ZERO; rows * channels];
    for (node, (basis, sample)) in grid.fit.iter().zip(samples).enumerate() {
        for j in 0..dim {
            let row = node * dim + j;
            let scale = (0..dim).fold(1.0_f64, |scale, i| {
                let z = sample.g[i * dim + j];
                scale.max(z.re.abs()).max(z.im.abs())
            });
            for i in 0..dim {
                let g = sample.g[i * dim + j] / scale;
                for k in 0..options.modes {
                    let mut entry = g * basis.values[k];
                    if i == j {
                        entry.re += basis.derivatives[k] / scale;
                    }
                    operator[(row, i * options.modes + k)] = entry;
                }
            }
            for channel in 0..channels {
                forcing[channel * rows + row] = sample.f[channel * dim + j] / scale;
            }
        }
    }
    cancellation::checkpoint().map_err(|error| error.to_string())?;
    let svd = operator
        .thin_svd()
        .map_err(|_| "Levin complex SVD did not converge")?;
    let singular = svd.S().column_vector();
    let cutoff = options.rank_tolerance.max(rows as f64 * f64::EPSILON) * singular[0].re;
    let mut rank = 0;
    let mut coefficients = vec![Complex64::ZERO; n * channels];
    let left = svd.U();
    let right = svd.V();
    for (j, sigma) in singular.iter().enumerate() {
        if !sigma.is_finite() || sigma.re < 0.0 {
            return Err("Levin SVD returned an invalid singular value".into());
        }
        if sigma.re <= cutoff {
            continue;
        }
        rank += 1;
        for (rhs, output) in forcing
            .chunks_exact(rows)
            .zip(coefficients.chunks_exact_mut(n))
        {
            let projection: Complex64 = rhs
                .iter()
                .enumerate()
                .map(|(i, &v)| left[(i, j)].conj() * v)
                .sum();
            let factor = projection / sigma.re;
            for (i, coefficient) in output.iter_mut().enumerate() {
                *coefficient += right[(i, j)] * factor;
            }
        }
    }
    if rank == 0 || coefficients.iter().any(|z| !z.is_finite()) {
        return Err("Levin SVD produced no finite resolved solution".into());
    }
    Ok(Solution { rank, coefficients })
}

#[derive(Clone)]
struct Endpoint {
    x: f64,
    y: Rc<[Complex64]>,
}

impl Endpoint {
    fn new(
        problem: &Problem<'_>,
        x: f64,
    ) -> Result<Self, String> {
        Ok(Self {
            x,
            y: problem.state(x)?,
        })
    }
}

struct Panel {
    ends: [Endpoint; 2],
    estimates: Vec<Oscillatory>,
    priority: f64,
}

impl Ord for Panel {
    fn cmp(
        &self,
        other: &Self,
    ) -> Ordering {
        self.priority
            .total_cmp(&other.priority)
            .then_with(|| other.ends[0].x.total_cmp(&self.ends[0].x))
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

struct Probe<'a> {
    basis: &'a Basis,
    weight: f64,
    sample: Sample,
    y: Rc<[Complex64]>,
}

// Apply one solution to its endpoint functional and independently sampled
// differential residual. Normalize both vectors before multiplying them.
fn estimate(
    grid: &Grid,
    ends: &[Endpoint; 2],
    probes: &[Probe<'_>],
    coeff: &[Complex64],
    channel: usize,
    scales: &Scaling,
) -> Result<Oscillatory, String> {
    let dim = ends[0].y.len();
    let modes = coeff.len() / dim;
    let mut integral = Cdd::default();
    let mut magnitude = 0.0;
    for (edge, sign) in [-1.0, 1.0].into_iter().enumerate() {
        for (j, block) in coeff.chunks_exact(modes).enumerate() {
            let (value, _) = grid.ends[edge].evaluate(block);
            let term = value * (ends[edge].y[j] / scales.state[j]);
            integral += Cdd::new(term.re * sign, term.im * sign);
            magnitude += term.norm();
        }
    }
    let mut error = 0.0;
    let mut primitive = vec![(Complex64::ZERO, Complex64::ZERO); dim];
    for probe in probes {
        for (pair, block) in primitive.iter_mut().zip(coeff.chunks_exact(modes)) {
            *pair = probe.basis.evaluate(block);
        }
        for j in 0..dim {
            let f = probe.sample.f[channel * dim + j];
            let mut defect = f - primitive[j].1;
            let mut terms = f.norm() + primitive[j].1.norm();
            for (i, &(p, _)) in primitive.iter().enumerate() {
                let action = probe.sample.g[i * dim + j] * p;
                defect -= action;
                terms += action.norm();
            }
            let weight = probe.weight * (probe.y[j] / scales.state[j]).norm();
            error += weight * defect.norm();
            magnitude += weight * terms;
        }
    }
    error += 8.0 * f64::EPSILON * magnitude;
    let restore = |value| {
        scale_product(value, &scales.factors[channel], &[])
            .map_err(|_| "Levin estimate or defect is not representable")
    };
    Ok(Oscillatory {
        re: restore(integral.re.to_f64())?,
        im: restore(integral.im.to_f64())?,
        error: restore(error)?,
    })
}

const fn component_scale(z: Complex64) -> f64 {
    z.re.abs().max(z.im.abs())
}

fn panel(
    problem: &Problem<'_>,
    grid: &Grid,
    ends: [Endpoint; 2],
    options: LevinSystemOptions,
) -> Result<(Panel, usize), String> {
    cancellation::checkpoint().map_err(|error| error.to_string())?;
    let interval = Interval::new(ends[0].x, ends[1].x);
    let half = interval.extent * interval.half_factor;
    let physical = |t: f64| {
        let x = if t < 0.0 {
            interval.start + (1.0 + t) * half
        } else {
            interval.end - (1.0 - t) * half
        };
        if interval.start < x && x < interval.end {
            Ok(x)
        } else {
            Err(format!(
                "Levin nodes no longer resolve [{:e}, {:e}]",
                interval.start, interval.end
            ))
        }
    };
    let mut samples = Vec::with_capacity(grid.fit.len());
    let mut last = interval.end;
    for basis in &grid.fit {
        let x = physical(basis.t)?;
        if x >= last {
            return Err(format!("Levin collocation points coincide near {x:e}"));
        }
        last = x;
        samples.push(problem.sample(x)?);
    }
    let mut probes = Vec::with_capacity(grid.probes.len());
    for (basis, weight) in &grid.probes {
        let x = physical(basis.t)?;
        probes.push(Probe {
            basis,
            weight: *weight,
            sample: problem.sample(x)?,
            y: problem.state(x)?,
        });
    }
    let scales = Scaling::new(&ends, half, &samples, &probes);
    for sample in samples
        .iter_mut()
        .chain(probes.iter_mut().map(|probe| &mut probe.sample))
    {
        scales.apply(sample)?;
    }
    let solution = solve(grid, &samples, problem.dimension, problem.channels, options)?;
    let mut estimates = Vec::with_capacity(problem.channels);
    let mut priority = 0.0_f64;
    let columns = problem.dimension * options.modes;
    for (channel, block) in solution.coefficients.chunks_exact(columns).enumerate() {
        let result = estimate(grid, &ends, &probes, block, channel, &scales)?;
        priority = priority.max(result.error);
        estimates.push(result);
    }
    cancellation::checkpoint().map_err(|error| error.to_string())?;
    Ok((
        Panel {
            ends,
            estimates,
            priority,
        },
        solution.rank,
    ))
}

// Double-double updates preserve small leaves as larger ones are removed.
// Before returning we recompute from the active heap alone, so even extreme
// changes of scale cannot turn a stale subtraction into a success.
struct Totals {
    values: Vec<Cdd>,
    errors: Vec<Dd>,
    joint: Dd,
}

impl Totals {
    fn new(channels: usize) -> Self {
        Self {
            values: vec![Cdd::default(); channels],
            errors: vec![Dd::ZERO; channels],
            joint: Dd::ZERO,
        }
    }

    fn update(
        &mut self,
        item: &Panel,
        sign: f64,
    ) {
        self.joint += Dd::from_f64(sign * item.priority);
        for (i, z) in item.estimates.iter().enumerate() {
            self.values[i] += Cdd::new(sign * z.re, sign * z.im);
            self.errors[i] += Dd::from_f64(sign * z.error);
        }
    }

    fn target(
        &self,
        options: LevinSystemOptions,
    ) -> Result<f64, String> {
        let mut norm = 0.0_f64;
        for value in &self.values {
            let magnitude = value.norm();
            if !magnitude.is_finite() {
                return Err("Levin global integral overflow".into());
            }
            norm = norm.max(magnitude);
        }
        if !self.joint.is_finite() {
            return Err("Levin global error overflow".into());
        }
        Ok(options.abs_tol.max(options.rel_tol * norm))
    }

    fn estimates(
        &self,
        orientation: f64,
    ) -> Vec<Oscillatory> {
        self.values
            .iter()
            .zip(&self.errors)
            .map(|(value, error)| {
                Oscillatory {
                    re: orientation * value.re.to_f64(),
                    im: orientation * value.im.to_f64(),
                    error: error.to_f64(),
                }
            })
            .collect()
    }
}

fn integrate(
    problem: &Problem<'_>,
    bounds: [f64; 2],
    breaks: &[f64],
    options: LevinSystemOptions,
) -> Result<LevinReport<Vec<Oscillatory>>, String> {
    let columns = problem.validate(bounds, breaks, options)?;
    let [a, b] = bounds;
    let mut totals = Totals::new(problem.channels);
    let mut report = LevinReport {
        estimate: Vec::new(),
        joint_error: 0.0,
        panels: 0,
        factorizations: 0,
        columns,
        minimum_rank: 0,
        truncated_factorizations: 0,
    };
    if exact_eq(a, b) {
        report.estimate = totals.estimates(1.0);
        return Ok(report);
    }
    cancellation::checkpoint().map_err(|error| error.to_string())?;
    let grid = Grid::new(options.modes);
    report.minimum_rank = columns;
    let mut heap = BinaryHeap::new();
    let mut evaluate = |ends, totals: &mut Totals, heap: &mut BinaryHeap<Panel>| {
        let (item, rank) = panel(problem, &grid, ends, options)?;
        report.factorizations += 1;
        report.minimum_rank = report.minimum_rank.min(rank);
        report.truncated_factorizations += usize::from(rank < columns);
        totals.update(&item, 1.0);
        heap.push(item);
        Ok::<(), String>(())
    };
    let mut left = Endpoint::new(problem, a.min(b))?;
    for x in breaks.iter().copied().chain(std::iter::once(a.max(b))) {
        let right = Endpoint::new(problem, x)?;
        evaluate([left, right.clone()], &mut totals, &mut heap)?;
        left = right;
    }
    loop {
        cancellation::checkpoint().map_err(|error| error.to_string())?;
        if totals.joint.to_f64() <= totals.target(options)? || heap.len() >= options.max_panels {
            totals = Totals::new(problem.channels);
            for item in &heap {
                totals.update(item, 1.0);
            }
            let target = totals.target(options)?;
            let error = totals.joint.to_f64();
            if error <= target {
                report.estimate = totals.estimates(Interval::new(a, b).orientation());
                report.joint_error = error;
                report.panels = heap.len();
                return Ok(report);
            }
            if heap.len() >= options.max_panels {
                return Err(format!(
                    "Levin panel limit {} reached with estimated error {error:e} above {target:e}",
                    options.max_panels
                ));
            }
        }
        let worst = heap.pop().ok_or("Levin lost the active interval")?;
        totals.update(&worst, -1.0);
        let [left, right] = worst.ends;
        let x = f64::midpoint(left.x, right.x);
        if !(left.x < x && x < right.x) {
            return Err(format!(
                "Levin cannot bisect [{:e}, {:e}] further",
                left.x, right.x
            ));
        }
        let mid = Endpoint::new(problem, x)?;
        evaluate([left, mid.clone()], &mut totals, &mut heap)?;
        evaluate([mid, right], &mut totals, &mut heap)?;
    }
}
