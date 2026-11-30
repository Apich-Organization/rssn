//! Pointwise FP64 time-step updates with the original unfused rounding.

/// Adds a scaled increment with separate multiply and add operations.
pub fn add_scaled(
    out: &mut [f64],
    rate: &[f64],
    step: f64,
) {
    #[cfg(target_arch = "x86_64")]
    if out.len().min(rate.len()) >= 8 && super::has_avx2_fma() {
        // SAFETY: runtime detection verifies AVX2. The kernel uses bounded slices.
        return unsafe { add_scaled_avx2(out, rate, step) };
    }
    add_scaled_loop(out, rate, step);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn add_scaled_avx2(
    out: &mut [f64],
    rate: &[f64],
    step: f64,
) {
    add_scaled_loop(out, rate, step);
}

#[inline(always)]
fn add_scaled_loop(
    out: &mut [f64],
    rate: &[f64],
    step: f64,
) {
    for (state, &derivative) in out.iter_mut().zip(rate) {
        *state += step * derivative;
    }
}

/// Evaluates `state + step * rate` with a single rounding per component.
pub fn fused_stage(
    out: &mut [f64],
    state: &[f64],
    rate: &[f64],
    step: f64,
) {
    #[cfg(target_arch = "x86_64")]
    if out.len() >= 8 && super::has_avx2_fma() {
        // SAFETY: the runtime probe covers AVX2 and FMA.
        return unsafe { fused_stage_avx2(out, state, rate, step) };
    }
    fused_stage_loop(out, state, rate, step);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn fused_stage_avx2(
    out: &mut [f64],
    state: &[f64],
    rate: &[f64],
    step: f64,
) {
    fused_stage_loop(out, state, rate, step);
}

#[inline(always)]
fn fused_stage_loop(
    out: &mut [f64],
    state: &[f64],
    rate: &[f64],
    step: f64,
) {
    for ((out, &state), &rate) in out.iter_mut().zip(state).zip(rate) {
        *out = step.mul_add(rate, state);
    }
}

/// Accumulates classical RK4 stages with the original operation order.
pub fn rk4_finish(
    out: &mut [f64],
    rates: [&[f64]; 4],
    scale: f64,
) {
    #[cfg(target_arch = "x86_64")]
    if out.len() >= 8 && super::has_avx2_fma() {
        // SAFETY: the runtime probe covers AVX2 and FMA.
        return unsafe { rk4_finish_avx2(out, rates, scale) };
    }
    rk4_finish_loop(out, rates, scale);
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn rk4_finish_avx2(
    out: &mut [f64],
    rates: [&[f64]; 4],
    scale: f64,
) {
    rk4_finish_loop(out, rates, scale);
}

#[inline(always)]
fn rk4_finish_loop(
    out: &mut [f64],
    [k1, k2, k3, k4]: [&[f64]; 4],
    scale: f64,
) {
    for ((((state, &k1), &k2), &k3), &k4) in out.iter_mut().zip(k1).zip(k2).zip(k3).zip(k4) {
        *state += scale * (2.0_f64.mul_add(k3, 2.0_f64.mul_add(k2, k1)) + k4);
    }
}

#[cfg(test)]
mod tests {
    use super::add_scaled;

    #[test]
    fn time_step_preserves_unfused_rounding_and_nonfinite_zero_products() {
        let rates = [
            1.0 + f64::EPSILON,
            f64::INFINITY,
            -f64::INFINITY,
            -0.0,
            f64::MIN_POSITIVE,
            9.0,
            10.0,
            f64::MAX,
            2.0,
        ];
        let initial = [-1.0, 0.0, -0.0, -0.0, 0.0, 1.0, -10.0, -f64::MAX, 7.0, 3.0];
        for step in [1.0 - f64::EPSILON, -0.0, 0.25] {
            let mut actual = initial;
            add_scaled(&mut actual, &rates, step);
            for (index, got) in actual.into_iter().enumerate() {
                let want = rates
                    .get(index)
                    .map_or(initial[index], |rate| initial[index] + step * rate);
                assert!((want.is_nan() && got.is_nan()) || got.to_bits() == want.to_bits());
            }
        }
    }
}
