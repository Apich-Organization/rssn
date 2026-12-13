//! FP64 batches for independent particle updates.

/// Updates velocities in the original charge/mass, field, time-step order.
/// Each particle is independent, including the scalar tail.
pub fn pic_kick(
    v: &mut [f64],
    field: &[f64],
    charge: &[f64],
    mass: &[f64],
    dt: f64,
) {
    assert_eq!(v.len(), field.len());
    assert_eq!(v.len(), charge.len());
    assert_eq!(v.len(), mass.len());
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if v.len() >= 8 && super::has_avx2_or_neon() {
        // SAFETY: the CPU probe covers this architecture's vector features.
        return unsafe { pic_kick_vector(v, field, charge, mass, dt) };
    }
    #[cfg(target_arch = "riscv64")]
    if v.len() >= 8 && super::has_rvv() {
        // SAFETY: the probe covers V and the kernel bounds VL by the row lengths.
        return unsafe { super::lanes::pic_kick(v, [field, charge, mass], dt) };
    }
    pic_kick_loop(v, field, charge, mass, dt);
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn pic_kick_vector(
    v: &mut [f64],
    field: &[f64],
    charge: &[f64],
    mass: &[f64],
    dt: f64,
) {
    pic_kick_loop(v, field, charge, mass, dt);
}

#[inline(always)]
fn pic_kick_loop(
    v: &mut [f64],
    field: &[f64],
    charge: &[f64],
    mass: &[f64],
    dt: f64,
) {
    for (((velocity, &e), &q), &m) in v.iter_mut().zip(field).zip(charge).zip(mass) {
        *velocity += q / m * e * dt;
    }
}

/// Evaluates four consecutive target rows for the ordinary range of the softened
/// inverse-power field. A lane is one target, so source summation stays ordered.
/// The caller handles exceptional pairs with its range-preserving scalar kernel.
pub fn direct_four<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    first: usize,
    eps: f64,
) -> Option<[[f64; D]; 4]> {
    #[cfg(target_arch = "x86_64")]
    if super::has_avx2_fma() {
        // SAFETY: the runtime probe covers AVX2. All memory accesses use checked slices.
        return unsafe { direct_four_avx2(pos, src, first, eps) };
    }
    #[cfg(target_arch = "aarch64")]
    if super::has_neon() {
        // SAFETY: the probe covers NEON. The four targets form two FP64 vectors.
        return unsafe { direct_four_neon(pos, src, first, eps) };
    }
    #[cfg(target_arch = "riscv64")]
    if super::has_rvv() {
        // SAFETY: V guarantees at least four FP64 lanes with LMUL=2.
        return unsafe { super::lanes::direct_four(pos, src, first, eps) };
    }
    direct_four_loop(pos, src, first, eps)
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn direct_four_neon<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    first: usize,
    eps: f64,
) -> Option<[[f64; D]; 4]> {
    direct_four_loop(pos, src, first, eps)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn direct_four_avx2<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    first: usize,
    eps: f64,
) -> Option<[[f64; D]; 4]> {
    use std::arch::x86_64::__m256d;
    use std::arch::x86_64::_CMP_GE_OQ;
    use std::arch::x86_64::_CMP_LE_OQ;
    use std::arch::x86_64::_mm256_add_pd;
    use std::arch::x86_64::_mm256_and_pd;
    use std::arch::x86_64::_mm256_andnot_pd;
    use std::arch::x86_64::_mm256_blend_pd;
    use std::arch::x86_64::_mm256_cmp_pd;
    use std::arch::x86_64::_mm256_div_pd;
    use std::arch::x86_64::_mm256_movemask_pd;
    use std::arch::x86_64::_mm256_mul_pd;
    use std::arch::x86_64::_mm256_set1_pd;
    use std::arch::x86_64::_mm256_setr_pd;
    use std::arch::x86_64::_mm256_setzero_pd;
    use std::arch::x86_64::_mm256_sqrt_pd;
    use std::arch::x86_64::_mm256_storeu_pd;
    use std::arch::x86_64::_mm256_sub_pd;

    let targets = pos.get(first..first + 4)?;
    let axes: [__m256d; D] = std::array::from_fn(|k| {
        _mm256_setr_pd(targets[0][k], targets[1][k], targets[2][k], targets[3][k])
    });
    let zero = _mm256_setzero_pd();
    let one = _mm256_set1_pd(1.0);
    let soft = _mm256_set1_pd(eps * eps);
    let min = _mm256_set1_pd(f64::MIN_POSITIVE);
    let max = _mm256_set1_pd(f64::MAX);
    let sign = _mm256_set1_pd(-0.0);
    let mut sum = [zero; D];
    for (j, (point, &strength)) in pos.iter().zip(&src[..pos.len()]).enumerate() {
        let delta: [__m256d; D] =
            std::array::from_fn(|k| _mm256_sub_pd(_mm256_set1_pd(point[k]), axes[k]));
        let mut r2 = zero;
        for d in delta {
            r2 = _mm256_add_pd(r2, _mm256_mul_pd(d, d));
        }
        r2 = _mm256_add_pd(r2, soft);
        r2 = match j.wrapping_sub(first) {
            | 0 => _mm256_blend_pd::<1>(r2, one),
            | 1 => _mm256_blend_pd::<2>(r2, one),
            | 2 => _mm256_blend_pd::<4>(r2, one),
            | 3 => _mm256_blend_pd::<8>(r2, one),
            | _ => r2,
        };
        let denominator = if D == 3 {
            _mm256_mul_pd(r2, _mm256_sqrt_pd(r2))
        } else {
            r2
        };
        let weight = _mm256_div_pd(_mm256_set1_pd(strength), denominator);
        let normal = |v| {
            _mm256_and_pd(
                _mm256_cmp_pd::<_CMP_GE_OQ>(v, min),
                _mm256_cmp_pd::<_CMP_LE_OQ>(v, max),
            )
        };
        let mut good = normal(denominator);
        if strength != 0.0 {
            good = _mm256_and_pd(good, normal(_mm256_andnot_pd(sign, weight)));
        }
        if _mm256_movemask_pd(good) != 15 {
            return None;
        }
        for k in 0..D {
            sum[k] = _mm256_add_pd(sum[k], _mm256_mul_pd(delta[k], weight));
        }
    }
    let rows: [[f64; 4]; D] = sum.map(|v| {
        let mut lane = [0.0; 4];
        // SAFETY: four f64 lanes fit exactly and unaligned stores are supported.
        unsafe { _mm256_storeu_pd(lane.as_mut_ptr(), v) }
        lane
    });
    Some(std::array::from_fn(|l| std::array::from_fn(|k| rows[k][l])))
}

#[inline(always)]
fn direct_four_loop<const D: usize>(
    pos: &[[f64; D]],
    src: &[f64],
    first: usize,
    eps: f64,
) -> Option<[[f64; D]; 4]> {
    debug_assert!(D == 2 || D == 3);
    let targets = pos.get(first..first + 4)?;
    let axes: [[f64; 4]; D] = std::array::from_fn(|a| std::array::from_fn(|lane| targets[lane][a]));
    let mut sum = [[0.0; 4]; D];
    for (j, (point, &strength)) in pos.iter().zip(&src[..pos.len()]).enumerate() {
        let delta: [[f64; 4]; D] = std::array::from_fn(|axis| axes[axis].map(|x| point[axis] - x));
        let mut radius2 = [0.0; 4];
        for d in &delta {
            for lane in 0..4 {
                radius2[lane] += d[lane] * d[lane];
            }
        }
        for r in &mut radius2 {
            *r += eps * eps;
        }
        // Give the skipped diagonal a benign denominator, even at zero softening.
        let self_lane = j.wrapping_sub(first);
        if self_lane < 4 {
            radius2[self_lane] = 1.0;
        }
        let denominator = if D == 3 {
            radius2.map(|r| r * r.sqrt())
        } else {
            radius2
        };
        let weights = denominator.map(|r| strength / r);
        if !(denominator.iter().all(|r| r.is_normal())
            && (strength == 0.0 || weights.iter().all(|w| w.is_normal())))
        {
            return None;
        }
        for axis in 0..D {
            for lane in 0..4 {
                sum[axis][lane] += delta[axis][lane] * weights[lane];
            }
        }
    }
    Some(std::array::from_fn(|lane| {
        std::array::from_fn(|axis| sum[axis][lane])
    }))
}

/// Advances both wrapped and unwrapped positions by the same rounded displacement.
pub fn drift(
    position: &mut [f64],
    unwrapped: &mut [f64],
    velocity: &[f64],
    dt: f64,
) {
    assert_eq!(position.len(), unwrapped.len());
    assert_eq!(position.len(), velocity.len());
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if position.len() >= 8 && super::has_avx2_or_neon() {
        // SAFETY: the CPU probe covers this architecture's vector features.
        return unsafe { drift_vector(position, unwrapped, velocity, dt) };
    }
    #[cfg(target_arch = "riscv64")]
    if position.len() >= 8 && super::has_rvv() {
        // SAFETY: the probe covers V and the kernel bounds VL by the row lengths.
        return unsafe { super::lanes::drift(position, unwrapped, velocity, dt) };
    }
    drift_loop(position, unwrapped, velocity, dt);
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn drift_vector(
    position: &mut [f64],
    unwrapped: &mut [f64],
    velocity: &[f64],
    dt: f64,
) {
    drift_loop(position, unwrapped, velocity, dt);
}

#[inline(always)]
fn drift_loop(
    position: &mut [f64],
    unwrapped: &mut [f64],
    velocity: &[f64],
    dt: f64,
) {
    for ((x, xu), &v) in position.iter_mut().zip(unwrapped).zip(velocity) {
        let delta = dt * v;
        *x += delta;
        *xu += delta;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn particle_updates_match_ordered_loops() {
        let field: [f64; 37] = std::array::from_fn(|i| (i as f64 - 3.0) * 0.13);
        let mass = field.map(|e| 1.0 + e.abs());
        let charge = field.map(|e| 1.0 - e);
        let mut v = field;
        let mut want = field;
        pic_kick(&mut v, &field, &charge, &mass, -0.23);
        pic_kick_loop(&mut want, &field, &charge, &mass, -0.23);
        assert_eq!(v, want);
        let (mut x, mut xu) = (field, mass);
        let (mut wx, mut wxu) = (field, mass);
        drift(&mut x, &mut xu, &v, -0.21);
        drift_loop(&mut wx, &mut wxu, &want, -0.21);
        assert_eq!((x, xu), (wx, wxu));
    }

    fn check_field<const D: usize>() {
        let mut pos: [[f64; D]; 19] =
            std::array::from_fn(|i| std::array::from_fn(|k| (i * (k + 1)) as f64 * 0.23));
        let src: [f64; 19] = std::array::from_fn(|i| i as f64 - 5.0);
        for first in [0, 5, 15, 16] {
            for eps in [0.0, 0.01, 1e200] {
                assert_eq!(
                    direct_four(&pos, &src, first, eps),
                    direct_four_loop(&pos, &src, first, eps)
                );
            }
        }
        pos[7] = pos[0];
        assert_eq!(direct_four(&pos, &src, 4, 0.0), None);
    }

    #[test]
    fn target_lanes_preserve_order_and_reject_singular_pairs() {
        check_field::<2>();
        check_field::<3>();
    }
}
