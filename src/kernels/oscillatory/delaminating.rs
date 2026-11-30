//! Adaptive tensor Chebyshev collocation with the Levin PDE split into
//! independent fibers. See [Chen, Serkh, Bremer and Aubry, §5].
//!
//! [Chen, Serkh, Bremer and Aubry, §5]: https://arxiv.org/abs/2506.02424

#![allow(
    clippy::arithmetic_side_effects,
    clippy::cast_precision_loss,
    clippy::indexing_slicing,
    clippy::missing_docs_in_private_items,
    clippy::single_call_fn,
    reason = "small collocation grids with validated extents"
)]

use faer::prelude::Solve;
use num_complex::Complex64;

use super::Oscillatory;
use super::chebyshev_differentiation;
use super::chebyshev_points;
use super::gauss_legendre_rule;
use crate::cancellation;

const MAX_EDGE_PANELS: usize = 256;
const MAX_REFINEMENT_DEPTH: usize = 32;

/// Work and accuracy controls for [`levin_2d`].
#[derive(Clone, Copy, Debug)]
pub struct Levin2dOptions {
    /// Requested absolute tolerance on the complex integral.
    pub tolerance: f64,
    /// Chebyshev points per axis of a panel, from 8 through 32.
    pub points: usize,
    /// Maximum rectangle estimates, including the root and trial children.
    pub max_panels: usize,
}

impl Default for Levin2dOptions {
    fn default() -> Self {
        Self {
            tolerance: 1e-10,
            points: 12,
            max_panels: 4096,
        }
    }
}

/// Integrate an amplitude times a complex unit phasor over an oriented
/// rectangle. The phase callback returns `[angle, d_angle/dx, d_angle/dy]`
/// in radians. Bounds are `[[x_start, x_end], [y_start, y_end]]`.
///
/// Independent Chebyshev fiber solves reduce each rectangle to two
/// adaptive boundary integrals. Rank truncation and panel subdivision
/// support smooth phases with stationary points, including nonseparable
/// phases. A direct Gauss rule handles panels with small phase variation.
/// The reported absolute error is a heuristic based on subdivision.
/// The callbacks should be smooth on the rectangle.
/// Reversing one axis reverses the integral. An empty rectangle is zero and
/// does not sample the callbacks.
///
/// # Errors
/// Invalid controls or bounds, nonfinite samples, an unrepresentable
/// result, exhaustion of the refinement budget, or cancellation.
pub fn levin_2d(
    amplitude: &dyn Fn(f64, f64) -> Complex64,
    phase: &dyn Fn(f64, f64) -> [f64; 3],
    bounds: [[f64; 2]; 2],
    options: Levin2dOptions,
) -> Result<Oscillatory, String> {
    if !options.tolerance.is_finite()
        || options.tolerance <= 0.0
        || !(8..=32).contains(&options.points)
        || options.max_panels < 5
    {
        return Err(
            "2D Levin requires a positive finite tolerance, 8..=32 points and at least 5 panels"
                .into(),
        );
    }
    if !bounds.iter().flatten().all(|value| value.is_finite()) {
        return Err("2D Levin rectangle endpoints must be finite".into());
    }
    let rect = bounds.map(|[start, end]| Axis { start, end });
    if rect
        .iter()
        .any(|axis| crate::kernels::exact_eq(axis.start, axis.end))
    {
        return Ok(Estimate::default().oscillatory());
    }
    if rect.iter().any(|axis| !axis.width().is_finite()) {
        return Err("2D Levin rectangle widths must be finite".into());
    }
    let grid = Grid::new(options.points);
    let mut remaining = options.max_panels;
    let mut evaluate = |rectangle, tolerance| {
        if remaining == 0 {
            return Err("2D Levin rectangle budget exhausted".into());
        }
        remaining -= 1;
        cancellation::checkpoint().map_err(|error| error.to_string())?;
        grid.rectangle(amplitude, phase, rectangle, tolerance)
    };
    let root = evaluate(rect, options.tolerance)?;
    let mut pending = vec![(rect, root, options.tolerance, 0)];
    let mut result = Estimate::default();
    while let Some((rectangle, parent, tolerance, depth)) = pending.pop() {
        let [x, y] = rectangle;
        let [left, right] = x.split()?;
        let [bottom, top] = y.split()?;
        let children = [[left, bottom], [right, bottom], [left, top], [right, top]];
        let child_tol = 0.25 * tolerance;
        let mut fine = Estimate::default();
        let mut estimates = [None; 4];
        for (child, estimate) in children.into_iter().zip(&mut estimates) {
            *estimate = evaluate(child, child_tol)?;
        }
        let error =
            if let (Some(parent), [Some(a), Some(b), Some(c), Some(d)]) = (parent, estimates) {
                for child in [a, b, c, d] {
                    fine += child;
                }
                (fine.value - parent.value).norm() + fine.error + parent.error
            } else {
                f64::INFINITY
            };
        if error <= tolerance {
            result += Estimate { error, ..fine };
        } else {
            if depth == MAX_REFINEMENT_DEPTH || child_tol == 0.0 {
                return Err("2D Levin rectangle refinement did not meet the tolerance".into());
            }
            pending.extend(
                children
                    .into_iter()
                    .zip(estimates)
                    .rev()
                    .map(|(child, estimate)| (child, estimate, child_tol, depth + 1)),
            );
        }
    }
    result.checked().map(Estimate::oscillatory)
}

#[derive(Clone, Copy, Default)]
struct Estimate {
    value: Complex64,
    error: f64,
}

impl Estimate {
    fn checked(self) -> Result<Self, String> {
        if self.value.is_finite() && self.error.is_finite() {
            Ok(self)
        } else {
            Err("2D Levin estimates are not finite".into())
        }
    }

    const fn oscillatory(self) -> Oscillatory {
        Oscillatory {
            re: self.value.re,
            im: self.value.im,
            error: self.error,
        }
    }
}

impl std::ops::AddAssign for Estimate {
    fn add_assign(
        &mut self,
        rhs: Self,
    ) {
        self.value += rhs.value;
        self.error += rhs.error;
    }
}

#[derive(Clone, Copy)]
struct Axis {
    start: f64,
    end: f64,
}

impl Axis {
    const fn width(self) -> f64 {
        self.end - self.start
    }

    const fn half(self) -> f64 {
        0.5 * self.width()
    }

    const fn at(
        self,
        t: f64,
    ) -> f64 {
        let unit = f64::midpoint(1.0, t);
        self.start * (1.0 - unit) + self.end * unit
    }

    fn split(self) -> Result<[Self; 2], String> {
        let mid = f64::midpoint(self.start, self.end);
        if crate::kernels::exact_eq(mid, self.start) || crate::kernels::exact_eq(mid, self.end) {
            return Err("2D Levin cannot further subdivide the interval".into());
        }
        Ok([
            Self {
                start: self.start,
                end: mid,
            },
            Self {
                start: mid,
                end: self.end,
            },
        ])
    }
}

#[derive(Clone, Copy)]
struct Phase {
    angle: f64,
    slopes: [f64; 2],
}

impl Phase {
    fn sampled(
        values: [f64; 3],
        axes: [Axis; 2],
    ) -> Result<Self, String> {
        let [angle, dx, dy] = values;
        let slopes = [dx * axes[0].half(), dy * axes[1].half()];
        if angle.is_finite() && slopes.iter().all(|slope| slope.is_finite()) {
            Ok(Self { angle, slopes })
        } else {
            Err("2D Levin samples require finite angles and scaled derivatives".into())
        }
    }
}

// One component of a weighted sum. Real and imaginary parts can differ by
// hundreds of orders of magnitude, including for a constant complex amplitude.
#[derive(Default)]
struct WeightedSum {
    scale: f64,
    sum: f64,
}

impl WeightedSum {
    fn add(
        &mut self,
        sample: f64,
        weight: f64,
    ) {
        if sample == 0.0 || weight == 0.0 {
            return;
        }
        let magnitude = sample.abs();
        if self.sum == 0.0 {
            self.scale = magnitude;
        } else if magnitude > self.scale {
            self.sum *= self.scale / magnitude;
            self.scale = magnitude;
        }
        self.sum += weight * (sample / self.scale);
    }

    fn integral(
        &self,
        dx: f64,
        dy: f64,
    ) -> Result<f64, String> {
        if self.sum == 0.0 {
            return Ok(0.0);
        }
        let factors = [self.scale, dx.abs(), dy.abs(), 0.25];
        super::scale_product(self.sum, &factors, &[])
            .map(|value| value * dx.signum() * dy.signum())
            .map_err(|_| "2D Levin integral is not representable".into())
    }
}

struct Grid {
    nodes: Vec<f64>,
    gauss: Vec<(f64, f64)>,
    differentiation: faer::Mat<f64>,
    derivative_norm: f64,
}

impl Grid {
    fn new(points: usize) -> Self {
        let nodes = chebyshev_points(points);
        let (gauss_nodes, weights) = gauss_legendre_rule(points);
        let gauss = gauss_nodes.into_iter().zip(weights).collect();
        let mut differentiation = faer::Mat::<f64>::zeros(points, points);
        chebyshev_differentiation(&nodes, |i, j, value| differentiation[(i, j)] = value);
        let derivative_norm = (0..points).fold(0.0_f64, |norm, i| {
            norm.max((0..points).map(|j| differentiation[(i, j)].abs()).sum())
        });
        Self {
            nodes,
            gauss,
            differentiation,
            derivative_norm,
        }
    }

    fn rectangle(
        &self,
        amplitude: &dyn Fn(f64, f64) -> Complex64,
        phase: &dyn Fn(f64, f64) -> [f64; 3],
        axes: [Axis; 2],
        tolerance: f64,
    ) -> Result<Option<Estimate>, String> {
        let n = self.nodes.len();
        let coordinates =
            axes.map(|axis| self.nodes.iter().map(|&t| axis.at(t)).collect::<Vec<_>>());
        let mut grid = Vec::with_capacity(n * n);
        let mut max_slopes = [0.0_f64; 2];
        let mut min_angle = f64::INFINITY;
        let mut max_angle = f64::NEG_INFINITY;
        for &y in &coordinates[1] {
            for &x in &coordinates[0] {
                let sample = Phase::sampled(phase(x, y), axes)?;
                for (max, slope) in max_slopes.iter_mut().zip(sample.slopes) {
                    *max = max.max(slope.abs());
                }
                min_angle = min_angle.min(sample.angle);
                max_angle = max_angle.max(sample.angle);
                grid.push(sample.slopes);
            }
        }
        if max_angle - min_angle <= 2.0 * self.direct_limit()
            && max_slopes
                .into_iter()
                .all(|slope| slope <= self.direct_limit())
        {
            // Accumulate in amplitude units first. Multiplying either physical
            // width into a partial sum may overflow or underflow even when the
            // integral over the rectangle is representable.
            let mut real = WeightedSum::default();
            let mut imag = WeightedSum::default();
            for &(ty, wy) in &self.gauss {
                let y = axes[1].at(ty);
                for &(tx, wx) in &self.gauss {
                    let x = axes[0].at(tx);
                    let value = amplitude(x, y);
                    let angle = phase(x, y)[0];
                    if !value.is_finite() || !angle.is_finite() {
                        return Err(
                            "2D Levin quadrature requires finite amplitudes and phases".into()
                        );
                    }
                    let phasor = Complex64::from_polar(wx * wy, angle);
                    real.add(value.re, phasor.re);
                    real.add(value.im, -phasor.im);
                    imag.add(value.re, phasor.im);
                    imag.add(value.im, phasor.re);
                }
            }
            let [dx, dy] = axes.map(Axis::width);
            let value = Complex64::new(real.integral(dx, dy)?, imag.integral(dx, dy)?);
            return Ok(Some(Estimate { value, error: 0.0 }));
        }

        let inner = usize::from(max_slopes[1] > max_slopes[0]);
        let outer = 1 - inner;
        let xy = |u, v| if inner == 0 { (u, v) } else { (v, u) };
        let mut start_values = Vec::with_capacity(n);
        let mut end_values = Vec::with_capacity(n);
        let mut slopes = vec![0.0; n];
        let mut rhs = vec![Complex64::ZERO; n];
        for (j, &v) in coordinates[outer].iter().enumerate() {
            for (i, &u) in coordinates[inner].iter().enumerate() {
                let (x, y) = xy(u, v);
                let index = if inner == 0 {
                    j * n + i
                } else {
                    i * n + j
                };
                slopes[i] = grid[index][inner];
                rhs[i] = amplitude(x, y);
            }
            let [start, end] = self.solve_fiber(&slopes, &rhs)?;
            end_values.push(end * axes[inner].half());
            start_values.push(start * axes[inner].half());
        }
        let edge = |u, values: &[Complex64]| {
            self.edge(
                axes[outer],
                values,
                &|v| {
                    let (x, y) = xy(u, v);
                    let values = phase(x, y);
                    (values[0], values[outer + 1])
                },
                0.0625 * tolerance,
            )
        };
        let Some(end) = edge(axes[inner].end, &end_values)? else {
            return Ok(None);
        };
        let Some(start) = edge(axes[inner].start, &start_values)? else {
            return Ok(None);
        };
        Estimate {
            value: end.value - start.value,
            error: end.error + start.error,
        }
        .checked()
        .map(Some)
    }

    const fn direct_limit(&self) -> f64 {
        0.25 * self.nodes.len() as f64
    }

    fn solve_fiber(
        &self,
        slopes: &[f64],
        rhs: &[Complex64],
    ) -> Result<[Complex64; 2], String> {
        if !rhs.iter().all(|value| value.is_finite()) {
            return Err("2D Levin amplitude must be finite on the rectangle".into());
        }
        let n = self.nodes.len();
        let scale = slopes
            .iter()
            .fold(self.derivative_norm, |scale, slope| scale.max(slope.abs()));
        let matrix = faer::Mat::from_fn(n, n, |i, j| {
            Complex64::new(
                self.differentiation[(i, j)] / scale,
                if i == j {
                    slopes[i] / scale
                } else {
                    0.0
                },
            )
        });
        let endpoints = if slopes
            .iter()
            .all(|slope| slope.abs() > self.derivative_norm)
        {
            // Strict diagonal dominance controls conditioning here. At
            // lower slopes a discrete model can resolve the nullspace.
            let p = matrix
                .partial_piv_lu()
                .solve(faer::Col::from_fn(n, |i| rhs[i] / scale));
            [p[n - 1], p[0]]
        } else {
            let svd = matrix
                .thin_svd()
                .map_err(|_| "2D Levin fiber SVD did not converge")?;
            let singular = svd.S().column_vector();
            let left = svd.U();
            let right = svd.V();
            let cutoff = (n as f64) * f64::EPSILON * singular[0].re;
            let mut endpoints = [Complex64::ZERO; 2];
            for (j, sigma) in singular
                .iter()
                .enumerate()
                .take_while(|(_, sigma)| sigma.re > cutoff)
            {
                let projection: Complex64 = rhs
                    .iter()
                    .enumerate()
                    .map(|(i, &f)| left[(i, j)].conj() * (f / scale))
                    .sum();
                let coefficient = projection / sigma.re;
                endpoints[0] += right[(n - 1, j)] * coefficient;
                endpoints[1] += right[(0, j)] * coefficient;
            }
            endpoints
        };
        if endpoints.iter().all(|value| value.is_finite()) {
            Ok(endpoints)
        } else {
            Err("2D Levin collocation solution is not finite".into())
        }
    }

    fn edge(
        &self,
        whole: Axis,
        values: &[Complex64],
        phase: &dyn Fn(f64) -> (f64, f64),
        tolerance: f64,
    ) -> Result<Option<Estimate>, String> {
        let sample = |t| interpolate(&self.nodes, values, t);
        let rule = |local: Axis| -> Result<Complex64, String> {
            let mut slopes = Vec::with_capacity(self.nodes.len());
            let physical_half = whole.half() * local.half();
            let mut min_angle = f64::INFINITY;
            let mut max_angle = f64::NEG_INFINITY;
            let mut angles = Vec::with_capacity(self.nodes.len());
            for &node in &self.nodes {
                let (angle, derivative) = phase(whole.at(local.at(node)));
                let slope = derivative * physical_half;
                if !angle.is_finite() || !slope.is_finite() {
                    return Err(
                        "2D Levin edge requires finite angles and scaled derivatives".into(),
                    );
                }
                min_angle = min_angle.min(angle);
                max_angle = max_angle.max(angle);
                angles.push(angle);
                slopes.push(slope);
            }
            let result = if slopes
                .iter()
                .all(|&slope| slope.abs() <= self.direct_limit())
                && max_angle - min_angle <= 2.0 * self.direct_limit()
            {
                self.gauss
                    .iter()
                    .map(|&(node, weight)| {
                        let t = local.at(node);
                        let (angle, _) = phase(whole.at(t));
                        sample(t) * Complex64::from_polar(weight, angle)
                    })
                    .sum()
            } else {
                let rhs = self
                    .nodes
                    .iter()
                    .map(|&node| sample(local.at(node)))
                    .collect::<Vec<_>>();
                let [start, end] = self.solve_fiber(&slopes, &rhs)?;
                Complex64::from_polar(1.0, angles[0]) * end
                    - Complex64::from_polar(1.0, angles[angles.len() - 1]) * start
            } * physical_half;
            result
                .is_finite()
                .then_some(result)
                .ok_or_else(|| "2D Levin edge estimate is not finite".into())
        };
        let axis = Axis {
            start: -1.0,
            end: 1.0,
        };
        let mut pending = vec![(axis, rule(axis)?, tolerance)];
        let mut remaining = MAX_EDGE_PANELS;
        let mut result = Estimate::default();
        while let Some((local, coarse, tol)) = pending.pop() {
            if remaining < 2 {
                // A smaller rectangle rebuilds the boundary interpolant, which
                // is cheaper than continuing to refine a poorly resolved edge.
                return Ok(None);
            }
            remaining -= 2;
            cancellation::checkpoint().map_err(|error| error.to_string())?;
            let [left, right] = local.split()?;
            let a = rule(left)?;
            let b = rule(right)?;
            let fine = a + b;
            let error = (fine - coarse).norm();
            if error <= tol {
                result += Estimate { value: fine, error };
            } else {
                pending.push((right, b, 0.5 * tol));
                pending.push((left, a, 0.5 * tol));
            }
        }
        result.checked().map(Some)
    }
}

fn interpolate(
    nodes: &[f64],
    values: &[Complex64],
    t: f64,
) -> Complex64 {
    let mut numerator = Complex64::ZERO;
    let mut denominator = 0.0;
    for (i, (&node, &value)) in nodes.iter().zip(values).enumerate() {
        let delta = t - node;
        if delta.abs() <= f64::EPSILON {
            return value;
        }
        let parity = if i.is_multiple_of(2) {
            1.0
        } else {
            -1.0
        };
        let weight = if i == 0 || i + 1 == nodes.len() {
            0.5 * parity
        } else {
            parity
        };
        let term = weight / delta;
        numerator += value * term;
        denominator += term;
    }
    numerator / denominator
}
