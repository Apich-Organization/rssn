//! Endpoint completion for the finite tanh–sinh rule.
//!
//! If the first representable interior point is at distance δ, simply dropping
//! nodes rounded to the endpoint loses O(δ^(1+α)) for f ~ d^α. Halving the DE
//! step cannot recover that mass. Instead fit the asymptote on a geometric
//! stencil, integrate [0,h] analytically, and run DE on the remaining interval.
//! The fit also transports samples from rounded coordinates to ideal distances.
//!
//! Two local models, with t = log(d/h), cover distinct singularities:
//!
//! * f(h) exp(α t + c (exp(t) - 1)), a smooth multiplier to first order.
//! * f(h) exp(α t) (1 + b t), a repeated Mellin exponent.
//!
//! The first model's consecutive log ratios are affine in 4^j. For the second,
//! `y_j = f(4^j h)/f(h) = r^j (1+j b log 4)`, hence
//! (r-y_1)^2 = y_1^2-y_2. Both roots are checked against independent samples
//! on *both* sides of the fit. A discrepancy amplified by the distance to the
//! integrability threshold enters the stopping test. As with other sampled
//! quadratures this cannot detect a change of asymptote below the last probe.

#![allow(
    clippy::single_call_fn,
    reason = "separate local fitting, integration and transport of the endpoint model"
)]

use super::Integral;

const STEP: f64 = std::f64::consts::LN_2 * 2.0;

#[derive(Clone, Copy, Default)]
struct Model {
    alpha: f64,
    linear: f64,
    log: f64,
}

impl Model {
    // Relative discrepancy in log space at two withheld stencil points.
    fn defect(
        self,
        inner: f64,
        outer: f64,
    ) -> f64 {
        let residual = |j: f64, y: f64| {
            let t = STEP * j;
            let fit = self.alpha * t + self.linear * t.exp_m1() + (self.log * t).ln_1p();
            (fit - y.ln()).abs()
        };
        let near = residual(-1.0, inner);
        let far = residual(3.0, outer);
        if near.is_finite() && far.is_finite() {
            near.max(far)
        } else {
            f64::INFINITY
        }
    }

    fn fit(
        inner: f64,
        first: f64,
        second: f64,
        outer: f64,
    ) -> (Self, f64) {
        let first_log = first.ln();
        let curvature = (second / first).ln() - first_log;
        let smooth = Self {
            alpha: (first_log - curvature / 3.0) / STEP,
            linear: curvature / 9.0,
            log: 0.0,
        };
        // Integrate the linear term in exp(c (d/h - 1)) explicitly.
        // Include its Taylor remainder in the acceptance criterion.
        let mut best = (smooth, smooth.defect(inner, outer) + smooth.linear.powi(2));
        // A split inferred from roundoff alone perturbs α by sqrt(ε).
        // Far below the stencil this can dominate a nearly divergent tail.
        if curvature < -32.0 * f64::EPSILON {
            let split = (-curvature.exp_m1()).sqrt();
            for delta in [-split, split] {
                let repeated = Self {
                    alpha: (first_log + delta.ln_1p()) / STEP,
                    linear: 0.0,
                    log: -delta / ((1.0 + delta) * STEP),
                };
                let defect = repeated.defect(inner, outer);
                if defect < best.1 {
                    best = (repeated, defect);
                }
            }
        }
        best
    }
}

#[derive(Default)]
pub(super) struct Tail {
    pub(super) width: f64,
    model: Model,
    mass: f64,
    error: f64,
}

impl Tail {
    pub(super) fn estimate(
        f: &impl Fn(f64) -> f64,
        end: f64,
        towards: f64,
        half: f64,
        evaluations: &mut usize,
    ) -> Self {
        let inward = |d: f64| end + d.copysign(towards - end);
        let adjacent = if towards > end {
            end.next_up()
        } else {
            end.next_down()
        };
        let ulp = (adjacent - end).abs();
        // Keep the holdout several ulps inside, using a power of two so that
        // all geometric displacements are exact near nonzero endpoints.
        let h = (half.log2().floor() - 45.0).exp2().max(32.0 * ulp);
        if h * 64.0 >= half || h <= 0.0 {
            return Self {
                error: f64::INFINITY,
                ..Self::default()
            };
        }
        let mut sample = |d| {
            *evaluations = evaluations.saturating_add(1);
            f(inward(d))
        };
        let base = sample(h);
        let first = sample(4.0 * h);
        if !base.is_finite() || !first.is_finite() {
            return Self {
                mass: f64::NAN,
                error: f64::INFINITY,
                ..Self::default()
            };
        }
        // No singular growth. Keep the unmodified DE map.
        if base.abs() <= 1.001 * first.abs() {
            return Self::default();
        }
        let inner = sample(h / 4.0);
        let second = sample(16.0 * h);
        let outer = sample(64.0 * h);
        if !inner.is_finite() || !second.is_finite() || !outer.is_finite() {
            return Self {
                mass: f64::NAN,
                error: f64::INFINITY,
                ..Self::default()
            };
        }
        let (model, defect) = Model::fit(inner / base, first / base, second / base, outer / base);
        if defect > 1e-6 || !defect.is_finite() {
            // An unsupported shape still uses direct DE. Probe the smallest
            // usable displacement to estimate unresolved mass at rounded ends.
            let error = if ulp.is_normal() {
                let edge = sample(ulp);
                if edge.is_finite() {
                    4.0 * ulp * edge.abs()
                } else {
                    f64::INFINITY
                }
            } else {
                0.0
            };
            return Self {
                error,
                ..Self::default()
            };
        }
        let power = 1.0 + model.alpha;
        if power <= 8.0 * f64::EPSILON {
            return Self {
                error: f64::INFINITY,
                ..Self::default()
            };
        }
        // At zero the direct DE map resolves hundreds of decades. Keep its
        // faster convergence for mild powers that already decay sufficiently
        // before underflow, even with a logarithmic multiplier.
        if end == 0.0 && power * (half.ln() - f64::MIN_POSITIVE.ln()).min(700.0) >= 60.0 {
            return Self::default();
        }
        // ∫₀¹ u^α log u du = -1/(1+α)^2. The smooth correction
        // ∫₀¹ u^α (u-1) du = -1/((1+α)(2+α)).
        let scale = (h * base) / power;
        let mass = scale * (1.0 - model.linear / (power + 1.0) - model.log / power);
        let uncertainty = defect + 8.0 * f64::EPSILON;
        // Repeated exponents are ill-conditioned: differentiating the
        // root split adds an inverse separation to the exponent sensitivity.
        let conditioning = if model.log == 0.0 {
            1.0
        } else {
            1.0 + 1.0 / (STEP * model.log.abs())
        };
        let error = (scale.abs() + mass.abs()) * uncertainty * conditioning / power;
        Self {
            width: h,
            model,
            mass,
            error,
        }
    }

    // Shift the Jacobian by f(d_ideal)/f(d_actual). Only use local slope
    // corrections near the stencil, where subtracting coordinates is costly.
    pub(super) fn transport(
        &self,
        ideal: f64,
        actual: f64,
    ) -> f64 {
        if self.width <= 0.0 || actual <= 0.0 {
            return 1.0;
        }
        let dt = ((ideal - actual) / actual).ln_1p();
        let mut change = self.model.alpha * dt;
        if actual <= self.width * 64.0 {
            change += self.model.linear * ((ideal - actual) / self.width);
        }
        if self.model.log != 0.0 {
            let factor = 1.0 + self.model.log * (actual / self.width).ln();
            if factor.abs() > 1e-6 {
                return change.exp() * (1.0 + self.model.log * dt / factor);
            }
        }
        change.exp()
    }

    pub(super) fn combine(
        &self,
        right: &Self,
        evaluations: usize,
    ) -> Integral {
        Integral {
            value: self.mass + right.mass,
            error: self.error + right.error,
            evaluations,
            converged: false,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::tanh_sinh;
    use super::super::tanh_sinh_with_levels;

    #[test]
    fn nearly_divergent_translated_power_has_an_oriented_integral() {
        let p = 0.999;
        let f = |x: f64| {
            assert!(2.0 < x && x < 3.0);
            (3.0 - x).powf(-p)
        };
        let result = tanh_sinh(f, 3.0, 2.0, 1e-9);
        assert!(result.converged, "{result:?}");
        assert!((result.value * (1.0 - p) + 1.0).abs() < 1e-11, "{result:?}");
    }

    #[test]
    fn power_log_and_smooth_multiplier() {
        // Differentiate ∫₀¹ u^(-p) du with respect to p.
        let log = tanh_sinh(|x| (1.0 - x).ln() * (1.0 - x).powf(-0.99), 0.0, 1.0, 1e-9);
        assert!(
            log.converged && (log.value + 10_000.0).abs() < 1e-6,
            "{log:?}"
        );
        let smooth = tanh_sinh(|x| (2.0 - x) * (1.0 - x).powf(-0.9), 0.0, 1.0, 1e-11);
        assert!(
            smooth.converged && (smooth.value - 120.0 / 11.0).abs() < 1e-10,
            "{smooth:?}"
        );
    }

    #[test]
    fn both_tails_and_unresolved_poles() {
        let beta = tanh_sinh(|x| (x * (1.0 - x)).sqrt().recip(), 0.0, 1.0, 1e-12);
        assert!(
            beta.converged && (beta.value - std::f64::consts::PI).abs() < 1e-12,
            "{beta:?}"
        );
        let divergent = tanh_sinh_with_levels(|x| (1.0 - x).recip(), 0.0, 1.0, 1e-2, 5);
        assert!(
            !divergent.converged && divergent.error.is_infinite(),
            "{divergent:?}"
        );
        let unresolved = tanh_sinh(|_| panic!("no interior node"), 1.0, 1.0_f64.next_up(), 1e-9);
        assert!(!unresolved.converged && unresolved.evaluations == 0);
    }

    #[test]
    fn broad_interval_does_not_overflow_the_central_weight() {
        let scale = f64::MAX;
        let result = tanh_sinh(|_| scale.recip(), -scale, scale, 1e-11);
        assert!(
            result.converged && (result.value - 2.0).abs() < 1e-12,
            "{result:?}"
        );
    }
}
