//! Matrix-free exponential-integrator actions with a projected defect majorant.
//!
//! On a normalized interval of length one, apply the augmented generator
//! `M = [t A, B; 0, J]` to `[b_0 / scale; r e_1]`, where `J` is the lower
//! shift and `B_j = b_j / (scale r)`. The physical component times `scale`
//! is the requested sum by variation of constants. Only the physical
//! component is propagated across restarts. The other coordinates are
//! evaluated as `r s^i/i!` at normalized time `s`.
//!
//! For each Arnoldi projection let `nu_i` denote the norm left after the
//! i-th orthogonalization. Suppose `g` bounds the Euclidean logarithmic norm
//! of the projected Hessenberg matrix `H`. Its trailing principal blocks
//! satisfy the same bound. In `y = exp(u H) e_1`, the tail from coordinate
//! `i+1` is forced solely by `nu_i y_i`. Induction by variation of constants
//! gives `|y_m| <= exp(g u) u^(m-1) prod_{i<m}(nu_i/i)`.
//!
//! The residual norm is `beta nu_m |y_m|`, with `beta` the starting norm.
//! When `g` also bounds the logarithmic norm of the augmented generator,
//! convolution with its semigroup bounds the local error by
//! `beta exp(g h) h^m prod_{i<=m}(nu_i/i)`. Otherwise the same expression,
//! with nonnegative `g`, bounds just the integrated residual. This controls
//! the entire step even when the endpoint residual vanishes by oscillation.

use super::DenseError;
use super::Mat;
use super::expm;
use crate::kernels::simd::axpy_f64;
use crate::kernels::simd::dot_f64;
use crate::kernels::simd::scale_f64;
use crate::kernels::vector::norm;

/// Result and work counters of a matrix-free exponential-integrator action.
#[derive(Debug, Clone, PartialEq)]
pub struct PhiAction {
    /// Sum of the physical actions in the original input scale.
    pub value: Vec<f64>,
    /// Accumulated absolute projection error estimate in the Euclidean norm.
    /// Without a supplied growth bound this estimates the integrated defect.
    /// Floating-point roundoff is excluded in both cases.
    pub error_estimate: f64,
    /// Number of accepted intervals.
    pub steps: usize,
    /// Number of intervals shortened after reaching the Krylov space limit.
    pub shortened_steps: usize,
    /// Number of calls to the supplied operator.
    pub matvecs: usize,
}

/// Computes `sum_{j=0}^p phi_j(t A) b_j` by one augmented Krylov evolution.
///
/// Pass `coefficients = &[&b0, &b1, ..., &bp]` in increasing order. The
/// functions are `phi_j(z) = sum_{i>=0} z^i/(i+j)!`. Any additional powers
/// of the step size belong in the supplied vectors. The callback overwrites
/// its output with `A x` on the original space. It never sees the extra
/// coordinates. The zero-time case uses the factorial series directly.
///
/// `space` limits the Arnoldi dimension per restart. The algorithm grows the
/// basis only until it meets its budget or reaches this limit. A shorter
/// step is selected from the same projection without extra operator calls.
/// Storage for order `p`, dimension `n` and space `m` is
/// `O(np + (n+p)m + m²)`. No inverses of `A` are needed.
///
/// `tol` is an absolute Euclidean tolerance. With `Some(gamma)`, the caller
/// asserts `gamma >= lambda_max((t A + t A^T)/2)` **including the sign and
/// magnitude of t**. In exact arithmetic the reported estimate then bounds
/// the final projection error. With `None` it controls the integrated defect
/// of the augmented evolution, which can be amplified by a growing semigroup.
/// Neither estimate accounts for roundoff or error in the callback.
///
/// # Errors
/// Returns [`DenseError::Shape`] for an empty list, incompatible vector sizes,
/// a zero space limit or nonpositive tolerance. Non-finite inputs or operator
/// outputs give [`DenseError::NonFinite`]. Returns [`DenseError::NoConvergence`]
/// on arithmetic failure, a required substep smaller than `1e-12` of the
/// interval or more than 100,000 steps. Cancellation and errors from the
/// small projected exponential propagate.
pub fn phi_krylov<A: Fn(&[f64], &mut [f64])>(
    apply: A,
    coefficients: &[&[f64]],
    t: f64,
    space: usize,
    tol: f64,
    log_norm_bound: Option<f64>,
) -> Result<PhiAction, DenseError> {
    let (&initial, forcing) = coefficients.split_first().ok_or(DenseError::Shape)?;
    let n = initial.len();
    if !t.is_finite() || !tol.is_finite() || log_norm_bound.is_some_and(|x| !x.is_finite()) {
        return Err(DenseError::NonFinite);
    }
    if space == 0 || tol <= 0.0 || forcing.iter().any(|b| b.len() != n) {
        return Err(DenseError::Shape);
    }
    crate::cancellation::checkpoint()?;
    let mut scale = 0.0_f64;
    for &column in coefficients {
        for &x in column {
            if !x.is_finite() {
                return Err(DenseError::NonFinite);
            }
            scale = scale.max(x.abs());
        }
    }
    let mut report = PhiAction {
        value: vec![0.0; n],
        error_estimate: 0.0,
        steps: 0,
        shortened_steps: 0,
        matvecs: 0,
    };
    if scale == 0.0 {
        return Ok(report);
    }
    if t == 0.0 {
        for (j, &column) in coefficients.iter().enumerate().rev() {
            for (value, &x) in report.value.iter_mut().zip(column) {
                *value = x + *value / (j + 1) as f64;
                if !value.is_finite() {
                    return Err(DenseError::NoConvergence);
                }
            }
        }
        return Ok(report);
    }
    let p = forcing
        .iter()
        .rposition(|b| b.iter().any(|x| *x != 0.0))
        .map_or(0, |j| j + 1);
    let dimension = n.checked_add(p).ok_or(DenseError::Shape)?;
    let normalized = |v: &[f64]| -> Result<Vec<f64>, DenseError> {
        v.iter()
            .map(|&x| {
                let y = x / scale;
                if y == 0.0 && x != 0.0 {
                    Err(DenseError::NoConvergence)
                } else {
                    Ok(y)
                }
            })
            .collect()
    };
    report.value = normalized(initial)?;
    let mut columns = forcing
        .iter()
        .take(p)
        .map(|b| normalized(b))
        .collect::<Result<Vec<_>, _>>()?;
    // Balance the nilpotent chain by making ||B||_F <= 1. This keeps the
    // comparison growth independent of the number and size of the vectors.
    let frob = columns.iter().fold(0.0_f64, |sum, b| sum.hypot(norm(b)));
    let chain_scale = frob.max(1.0);
    for column in &mut columns {
        scale_f64(chain_scale.recip(), column);
    }
    let physical = log_norm_bound.unwrap_or(0.0).max(0.0);
    let growth = log_norm_bound.map(|_| {
        if p == 0 {
            return physical;
        }
        // Rayleigh quotient on (||x||,||z||). The two diagonal entries
        // bound the symmetric parts of tA and J, the cross term is ||B||_F.
        let shift = if p > 1 { 1.0 } else { 0.0 };
        0.5 * physical + 0.5 * shift + 0.5 * (physical - shift).hypot(frob / chain_scale)
    });
    let augmented = |direction: &[f64], image: &mut [f64]| {
        let (x, z) = direction.split_at(n);
        let (y, tail) = image.split_at_mut(n);
        apply(x, y);
        if !y.iter().all(|v| v.is_finite()) {
            return Err(DenseError::NonFinite);
        }
        scale_f64(t, y);
        for (&weight, column) in z.iter().zip(&columns) {
            axpy_f64(weight, column, y);
        }
        if let Some((first, rest)) = tail.split_first_mut() {
            *first = 0.0;
            for (out, src) in rest.iter_mut().zip(z) {
                *out = *src;
            }
        }
        Ok(())
    };
    let mut time = 0.0;
    while time < 1.0 {
        if report.steps >= 100_000 {
            return Err(DenseError::NoConvergence);
        }
        let mut start = Vec::with_capacity(dimension);
        start.extend_from_slice(&report.value);
        let mut power = chain_scale;
        for i in 1..=p {
            start.push(power);
            power *= time / i as f64;
        }
        let beta = norm(&start);
        if !beta.is_finite() {
            return Err(DenseError::NoConvergence);
        }
        if beta == 0.0 {
            break;
        }
        for x in &mut start {
            *x /= beta;
        }
        let budget = Budget {
            remaining: 1.0 - time,
            growth,
            base: beta.ln() + scale.ln() + physical * (1.0 - time),
            physical,
            target: tol.ln() + 0.9_f64.ln(),
        };
        let step = project(&augmented, start, space.min(dimension), &budget)?;
        report.matvecs += step.basis.len();
        report.steps += 1;
        report.shortened_steps += usize::from(step.h < budget.remaining);
        report.error_estimate += step.estimate;
        step.evaluate(beta, &mut report.value)?;
        time += step.h;
    }
    scale_f64(scale, &mut report.value);
    if report.error_estimate > tol || report.value.iter().any(|x| !x.is_finite()) {
        return Err(DenseError::NoConvergence);
    }
    Ok(report)
}

struct Budget {
    remaining: f64,
    growth: Option<f64>,
    base: f64,
    physical: f64,
    target: f64,
}

struct Step {
    basis: Vec<Vec<f64>>,
    hessenberg: Vec<Vec<f64>>,
    h: f64,
    estimate: f64,
}

impl Step {
    fn evaluate(
        &self,
        beta: f64,
        output: &mut [f64],
    ) -> Result<(), DenseError> {
        let m = self.basis.len();
        let mut projected = Mat::zeros(m, m);
        for (j, column) in self.hessenberg.iter().enumerate() {
            for (i, &v) in column.iter().take(m).enumerate() {
                projected.set(i, j, v * self.h);
            }
        }
        let e = expm(&projected)?;
        output.fill(0.0);
        for (j, direction) in self.basis.iter().enumerate() {
            axpy_f64(beta * e.at(j, 0), direction, output);
        }
        if output.iter().any(|x| !x.is_finite()) {
            return Err(DenseError::NoConvergence);
        }
        Ok(())
    }
}

fn project(
    apply: &impl Fn(&[f64], &mut [f64]) -> Result<(), DenseError>,
    start: Vec<f64>,
    limit: usize,
    budget: &Budget,
) -> Result<Step, DenseError> {
    let mut image = vec![0.0; start.len()];
    let mut basis = vec![start];
    let mut hessenberg = Vec::new();
    let mut log_product = budget.base;
    let mut row_bounds = Vec::<f64>::new();
    let mut previous_residual = 0.0;
    loop {
        crate::cancellation::checkpoint()?;
        let m = basis.len();
        apply(&basis[m - 1], &mut image)?;
        let mut column = vec![0.0; m];
        // Two passes of modified Gram-Schmidt. Retain even small nonzero
        // residuals in the bound, since small is relative to the tolerance.
        for _ in 0..2 {
            for (q, coefficient) in basis.iter().zip(&mut column) {
                let c = dot_f64(&image, q);
                *coefficient += c;
                axpy_f64(-c, q, &mut image);
            }
        }
        let residual = norm(&image);
        if !residual.is_finite() || column.iter().any(|v| !v.is_finite()) {
            return Err(DenseError::NoConvergence);
        }
        if residual == 0.0 || m == image.len() {
            hessenberg.push(column);
            return Ok(Step {
                basis,
                hessenberg,
                h: budget.remaining,
                estimate: 0.0,
            });
        }
        let growth = budget.growth.unwrap_or_else(|| {
            // Incremental Gershgorin bound on the symmetric part of H.
            // Only the last subdiagonal entry contributes from below.
            let mut last = column[m - 1];
            for (i, row) in row_bounds.iter_mut().enumerate() {
                let lower = if i + 2 == m {
                    previous_residual
                } else {
                    0.0
                };
                let edge = (0.5 * column[i] + 0.5 * lower).abs();
                *row += edge;
                last += edge;
            }
            row_bounds.push(last);
            row_bounds.iter().copied().fold(0.0, f64::max)
        });
        previous_residual = residual;
        column.push(residual);
        hessenberg.push(column);
        log_product += residual.ln() - (m as f64).ln();
        // Compare in log space to avoid losing tiny products or overflowing
        // growth factors. A step of length h may use h times the tolerance.
        let log_density =
            |h: f64| log_product + (m - 1) as f64 * h.ln() + (growth - budget.physical) * h;
        if log_density(budget.remaining) <= budget.target || m == limit {
            let mut h = budget.remaining;
            if log_density(h) > budget.target {
                // Monotone in h. The root depends only on scalar projection
                // data. No new operator calls or exponential trials are needed.
                let mut low = 1e-12;
                if h < low || log_density(low) > budget.target {
                    return Err(DenseError::NoConvergence);
                }
                let mut high = h;
                loop {
                    let mid = f64::midpoint(low, high);
                    if mid <= low || mid >= high {
                        break;
                    }
                    if log_density(mid) <= budget.target {
                        low = mid;
                    } else {
                        high = mid;
                    }
                }
                h = low;
            }
            let estimate = (log_density(h) + h.ln()).exp();
            if !estimate.is_finite() {
                return Err(DenseError::NoConvergence);
            }
            return Ok(Step {
                basis,
                hessenberg,
                h,
                estimate,
            });
        }
        for v in &mut image {
            *v /= residual;
        }
        basis.push(image.clone());
    }
}

#[cfg(test)]
mod tests {
    use super::DenseError;
    use super::Mat;
    use super::phi_krylov;
    use crate::kernels::matfun::expm_krylov;
    use crate::kernels::matfun::phi_matrices;

    #[test]
    fn normalized_doubling_on_singular_generator() -> Result<(), DenseError> {
        let a = Mat::from_rows(&[vec![0.0, 5.0], vec![0.0, 0.0]])?;
        let mut reciprocal = 1.0;
        for (k, phi) in phi_matrices(&a, 8)?.iter().enumerate() {
            // A² = 0, so exactly two terms survive at every order.
            assert!((phi.at(0, 0) - reciprocal).abs() < 1e-14);
            reciprocal /= (k + 1) as f64;
            assert!((phi.at(0, 1) - 5.0 * reciprocal).abs() < 1e-14);
        }
        Ok(())
    }

    #[test]
    fn signed_phi_combination_resets_chain_between_steps() -> Result<(), DenseError> {
        let x = [1.0, 0.0];
        let y = [0.0, 1.0];
        let report = phi_krylov(
            |v, w| w.copy_from_slice(&[-v[1], v[0]]),
            &[&x, &x, &y],
            -1.0,
            3,
            1e-3,
            Some(0.0),
        )?;
        // In complex notation phi_1(-i) + i phi_2(-i) = 1.
        let error = (report.value[0] - 1.0 - 1.0_f64.cos()).hypot(report.value[1] + 1.0_f64.sin());
        assert!(report.shortened_steps > 0 && report.matvecs <= 3 * report.steps);
        assert!(error <= report.error_estimate + 1e-12 && report.error_estimate <= 1e-3);
        Ok(())
    }

    #[test]
    fn a_zero_endpoint_residual_does_not_hide_an_oscillatory_integral() -> Result<(), DenseError> {
        let pi = std::f64::consts::PI;
        // The two-direction projection rotates by pi, with zero final
        // residual, but the omitted coordinate integrates sin(pi s).
        let value = expm_krylov(
            |v, w| w.copy_from_slice(&[-pi * v[1], pi * v[0], v[1]]),
            &[1.0, 0.0, 0.0],
            1.0,
            2,
            1e-2,
        )
        .ok_or(DenseError::NoConvergence)?;
        assert!((value[2] - 2.0 / pi).abs() < 2e-2);
        Ok(())
    }

    #[test]
    fn zero_time_skips_operator_and_nonfinite_images_fail() -> Result<(), DenseError> {
        let invalid = |_: &[f64], w: &mut [f64]| w.fill(f64::NAN);
        let b: &[&[f64]] = &[&[1.0], &[3.0], &[5.0]];
        let report = phi_krylov(invalid, b, 0.0, 2, 1e-9, None)?;
        assert_eq!(report.value, [6.5]);
        assert_eq!(report.matvecs, 0);
        assert_eq!(
            phi_krylov(invalid, b, 1.0, 2, 1e-9, None),
            Err(DenseError::NonFinite)
        );
        Ok(())
    }
}
