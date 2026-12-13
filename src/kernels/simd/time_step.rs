//! Pointwise FP64 time-step updates with the original unfused rounding.

/// Adds a scaled increment with separate multiply and add operations.
pub fn add_scaled(
    out: &mut [f64],
    rate: &[f64],
    step: f64,
) {
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if out.len().min(rate.len()) >= 8 && super::has_avx2_or_neon() {
        // SAFETY: the CPU probe covers this architecture's vector features.
        return unsafe { add_scaled_vector(out, rate, step) };
    }
    #[cfg(target_arch = "riscv64")]
    if out.len().min(rate.len()) >= 8 && super::has_rvv() {
        // SAFETY: the probe covers V and the kernel bounds VL by the row lengths.
        return unsafe { super::lanes::add_scaled(out, rate, step) };
    }
    add_scaled_loop(out, rate, step);
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn add_scaled_vector(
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
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if out.len() >= 8 && super::has_avx2_or_neon() {
        // SAFETY: the CPU probe covers this architecture's vector features.
        return unsafe { fused_stage_vector(out, state, rate, step) };
    }
    #[cfg(target_arch = "riscv64")]
    if out.len() >= 8 && super::has_rvv() {
        // SAFETY: the probe covers V and the kernel bounds VL by the row lengths.
        return unsafe { super::lanes::fused_stage(out, state, rate, step) };
    }
    fused_stage_loop(out, state, rate, step);
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn fused_stage_vector(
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
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if out.len() >= 8 && super::has_avx2_or_neon() {
        // SAFETY: the CPU probe covers this architecture's vector features.
        return unsafe { rk4_finish_vector(out, rates, scale) };
    }
    #[cfg(target_arch = "riscv64")]
    if out.len() >= 8 && super::has_rvv() {
        // SAFETY: the probe covers V and the kernel bounds VL by the row lengths.
        return unsafe { super::lanes::rk4_finish(out, rates, scale) };
    }
    rk4_finish_loop(out, rates, scale);
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn rk4_finish_vector(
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
    use super::*;

    #[test]
    fn fused_stages_stop_at_shortest_input() {
        let state: [f64; 37] = std::array::from_fn(|i| (i as f64) * 0.11);
        let rate = state.map(|r| r * 1.23);
        let mut out = rate;
        let mut want = out;
        fused_stage(&mut out, &state, &rate[..35], -0.33);
        fused_stage_loop(&mut want, &state, &rate[..35], -0.33);
        assert_eq!(out, want);
        let rates = [&state[..], &rate[..35], &state, &rate];
        rk4_finish(&mut out, rates, -0.17);
        rk4_finish_loop(&mut want, rates, -0.17);
        assert_eq!(out, want);
    }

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
