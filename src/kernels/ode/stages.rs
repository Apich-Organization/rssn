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
    let start = if n >= 16
        && (cfg!(target_feature = "avx") || crate::execution::host_environment().simd().avx2)
    {
        if let Base::State(y) = base {
            assert_eq!(y.len(), n);
        }
        for (rate, _) in terms {
            assert_eq!(rate.len(), n);
        }
        // SAFETY: the runtime probe covers AVX; the slices have matching lengths.
        #[allow(unsafe_code, reason = "FFI/JIT/SIMD boundary requires unsafe")]
        unsafe {
            combine_avx(out, base, scale, zero, &terms)
        }
    } else {
        0
    };
    #[cfg(not(target_arch = "x86_64"))]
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
