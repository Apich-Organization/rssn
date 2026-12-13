//! Ordered linear combinations of RK stage vectors. Each SIMD lane is an
//! independent state component; coefficients are accumulated in tableau order.

#[derive(Clone, Copy)]
pub(in crate::kernels) enum Base<'a> {
    /// Add the increment to an input state.
    State(&'a [f64]),
    /// Store the scaled combination itself.
    None,
}

/// Writes `base + scale * sum_j(weight_j * rate_j)`. The caller supplies the
/// signed zero of its original sum; multiplies and adds remain unfused.
#[inline]
pub(in crate::kernels) fn combine<const N: usize>(
    out: &mut [f64],
    base: Base<'_>,
    scale: f64,
    zero: f64,
    terms: [(&[f64], f64); N],
) {
    let n = out.len();
    #[cfg(target_arch = "x86_64")]
    let available = n >= 16
        && (cfg!(target_feature = "avx") || crate::execution::host_environment().simd().avx2);
    #[cfg(target_arch = "aarch64")]
    let available = n >= 16 && crate::kernels::simd::has_neon();
    #[cfg(target_arch = "riscv64")]
    let available = n >= 16 && crate::kernels::simd::has_rvv();
    #[cfg(any(
        target_arch = "x86_64",
        target_arch = "aarch64",
        target_arch = "riscv64"
    ))]
    let start = if available {
        if let Base::State(y) = base {
            assert_eq!(y.len(), n);
        }
        for (rate, _) in terms {
            assert_eq!(rate.len(), n);
        }
        // SAFETY: the runtime probe covers this vector backend; the slices have matching lengths.
        #[allow(unsafe_code, reason = "FFI/JIT/SIMD boundary requires unsafe")]
        unsafe {
            #[cfg(target_arch = "x86_64")]
            {
                combine_avx(out, base, scale, zero, &terms)
            }
            #[cfg(target_arch = "aarch64")]
            {
                combine_neon(out, base, scale, zero, &terms)
            }
            #[cfg(target_arch = "riscv64")]
            {
                let state = match base {
                    | Base::State(y) => Some(y),
                    | Base::None => None,
                };
                crate::kernels::simd::lanes::combine(out, state, [scale, zero], terms);
                n
            }
        }
    } else {
        0
    };
    #[cfg(not(any(
        target_arch = "x86_64",
        target_arch = "aarch64",
        target_arch = "riscv64"
    )))]
    let start = 0;
    for i in start..n {
        let mut sum = zero;
        for (rate, weight) in terms {
            sum += weight * rate[i];
        }
        let increment = scale * sum;
        out[i] = match base {
            | Base::None => increment,
            | Base::State(y) => y[i] + increment,
        };
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
#[allow(unsafe_code, reason = "FFI/JIT/SIMD boundary requires unsafe")]
unsafe fn combine_avx<const N: usize>(
    out: &mut [f64],
    base: Base<'_>,
    scale: f64,
    zero: f64,
    terms: &[(&[f64], f64); N],
) -> usize {
    use std::arch::x86_64::_mm256_add_pd;
    use std::arch::x86_64::_mm256_loadu_pd;
    use std::arch::x86_64::_mm256_mul_pd;
    use std::arch::x86_64::_mm256_set1_pd;
    use std::arch::x86_64::_mm256_storeu_pd;
    let weights = terms.map(|(_, weight)| _mm256_set1_pd(weight));
    let scale = _mm256_set1_pd(scale);
    let zero = _mm256_set1_pd(zero);
    let n = out.len() / 4 * 4;
    for i in (0..n).step_by(4) {
        // SAFETY: the caller checked each slice length; i+4 <= n <= out.len().
        unsafe {
            let mut sum = zero;
            for ((rate, _), weight) in terms.iter().zip(weights) {
                let values = _mm256_loadu_pd(rate.as_ptr().add(i));
                sum = _mm256_add_pd(sum, _mm256_mul_pd(weight, values));
            }
            let increment = _mm256_mul_pd(scale, sum);
            let value = match base {
                | Base::None => increment,
                | Base::State(y) => _mm256_add_pd(_mm256_loadu_pd(y.as_ptr().add(i)), increment),
            };
            _mm256_storeu_pd(out.as_mut_ptr().add(i), value);
        }
    }
    n
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
#[allow(unsafe_code, reason = "FFI/JIT/SIMD boundary requires unsafe")]
unsafe fn combine_neon<const N: usize>(
    out: &mut [f64],
    base: Base<'_>,
    scale: f64,
    zero: f64,
    terms: &[(&[f64], f64); N],
) -> usize {
    use std::arch::aarch64::vaddq_f64;
    use std::arch::aarch64::vdupq_n_f64;
    use std::arch::aarch64::vld1q_f64;
    use std::arch::aarch64::vmulq_f64;
    use std::arch::aarch64::vst1q_f64;
    let weights = terms.map(|(_, weight)| vdupq_n_f64(weight));
    let scale = vdupq_n_f64(scale);
    let zero = vdupq_n_f64(zero);
    let n = out.len() / 2 * 2;
    for i in (0..n).step_by(2) {
        // SAFETY: the caller checked each slice length; i+2 <= n <= out.len().
        unsafe {
            let mut sum = zero;
            for ((rate, _), weight) in terms.iter().zip(weights) {
                let values = vld1q_f64(rate.as_ptr().add(i));
                sum = vaddq_f64(sum, vmulq_f64(weight, values));
            }
            let increment = vmulq_f64(scale, sum);
            let value = match base {
                | Base::None => increment,
                | Base::State(y) => vaddq_f64(vld1q_f64(y.as_ptr().add(i)), increment),
            };
            vst1q_f64(out.as_mut_ptr().add(i), value);
        }
    }
    n
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_stage_sums_preserve_order_with_and_without_base() {
        let state: [f64; 37] = std::array::from_fn(|i| (i as f64) * 0.11);
        let rate = state.map(|y| y * 1.7);
        let terms = [(&state[..], -0.33), (&rate[..], 0.13), (&state[..], -0.45)];
        for base in [Base::State(&state), Base::None] {
            let mut out = [0.0; 37];
            combine(&mut out, base, 0.17, -0.0, terms);
            for (i, &value) in out.iter().enumerate() {
                let sum = terms.iter().fold(-0.0, |s, (r, w)| s + w * r[i]);
                let inc = 0.17 * sum;
                let expected = match base {
                    | Base::None => inc,
                    | Base::State(y) => y[i] + inc,
                };
                assert_eq!(value.to_bits(), expected.to_bits());
            }
        }
    }
}
