//! Contiguous fixed-edge finite-difference stencils for a single interior row.

/// Advances a row of the 2D explicit heat equation, leaving both endpoints alone.
pub fn heat_row(
    above: &[f64],
    row: &[f64],
    below: &[f64],
    out: &mut [f64],
    rx: f64,
    ry: f64,
) {
    assert_eq!(out.len(), row.len());
    assert_eq!(above.len(), row.len());
    assert_eq!(below.len(), row.len());
    let end = row.len().saturating_sub(1);
    #[cfg(target_arch = "riscv64")]
    if super::has_rvv() {
        // SAFETY: V is present, and all rows have equal lengths. Heat has no z faces.
        unsafe {
            super::lanes::stencil::<false, false>(
                [row, above, below, row, row],
                out,
                [rx, ry, 0.0],
            );
        }
        return;
    }
    let x = 1;
    #[cfg(target_arch = "x86_64")]
    let x = if super::has_avx2_fma() {
        // SAFETY: all four slices cover the same row, and the feature probe
        // covers the AVX and fused operations used by the vector loop.
        unsafe { heat_avx(above, row, below, out, rx, ry) }
    } else {
        x
    };
    #[cfg(target_arch = "aarch64")]
    let x = if super::has_neon() {
        // SAFETY: row bounds are checked above and NEON is available.
        unsafe { heat_neon(above, row, below, out, rx, ry) }
    } else {
        x
    };
    for i in x..end {
        let lap_x = (-2.0_f64).mul_add(row[i], row[i + 1]) + row[i - 1];
        let lap_y = (-2.0_f64).mul_add(row[i], below[i]) + above[i];
        out[i] = row[i] + rx * lap_x + ry * lap_y;
    }
}

/// Advances the interior of a 1D wave using the legacy CFL arithmetic.
pub fn wave_row_1d(
    out: &mut [f64],
    past: &[f64],
    current: &[f64],
    squared_spacing: f64,
    squared_distance: f64,
) {
    let interior = out.len() - 2;
    let out = &mut out[1..=interior];
    let past = &past[1..=interior];
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if interior >= 8 && super::has_avx2_or_neon() {
        // SAFETY: the CPU probe covers this architecture's vector features.
        unsafe {
            wave_row_1d_vector(out, past, current, squared_spacing, squared_distance);
        }
        return;
    }
    #[cfg(target_arch = "riscv64")]
    if interior >= 8 && current.len() >= 2 && super::has_rvv() {
        // SAFETY: the probe covers V and the kernel bounds VL by the row lengths.
        unsafe {
            super::lanes::wave_row_1d(out, past, current, squared_spacing, squared_distance);
        }
        return;
    }
    wave_row_1d_loop(out, past, current, squared_spacing, squared_distance);
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
unsafe fn wave_row_1d_vector(
    out: &mut [f64],
    past: &[f64],
    current: &[f64],
    dx2: f64,
    cdt2: f64,
) {
    wave_row_1d_loop(out, past, current, dx2, cdt2);
}

#[inline(always)]
fn wave_row_1d_loop(
    out: &mut [f64],
    past: &[f64],
    current: &[f64],
    dx2: f64,
    cdt2: f64,
) {
    for ((((next, &past), &left), &here), &right) in out
        .iter_mut()
        .zip(past)
        .zip(current)
        .zip(&current[1..])
        .zip(&current[2..])
    {
        let laplacian = (2.0_f64.mul_add(-here, left) + right) / dx2;
        *next = cdt2.mul_add(laplacian, 2.0_f64.mul_add(here, -past));
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn heat_avx(
    above: &[f64],
    row: &[f64],
    below: &[f64],
    out: &mut [f64],
    rx: f64,
    ry: f64,
) -> usize {
    use std::arch::x86_64::_mm256_add_pd;
    use std::arch::x86_64::_mm256_fmadd_pd;
    use std::arch::x86_64::_mm256_loadu_pd;
    use std::arch::x86_64::_mm256_mul_pd;
    use std::arch::x86_64::_mm256_set1_pd;
    use std::arch::x86_64::_mm256_storeu_pd;
    let mut x = 1;
    let neg_two = _mm256_set1_pd(-2.0);
    let rx = _mm256_set1_pd(rx);
    let ry = _mm256_set1_pd(ry);
    // SAFETY: x+4 < width bounds the right neighbor of the last SIMD lane;
    // x >= 1 bounds its left neighbor. All loads and stores may be unaligned.
    unsafe {
        while x + 4 < row.len() {
            let center = _mm256_loadu_pd(row.as_ptr().add(x));
            let right = _mm256_loadu_pd(row.as_ptr().add(x + 1));
            let left = _mm256_loadu_pd(row.as_ptr().add(x - 1));
            let down = _mm256_loadu_pd(below.as_ptr().add(x));
            let up = _mm256_loadu_pd(above.as_ptr().add(x));
            let dx = _mm256_add_pd(_mm256_fmadd_pd(neg_two, center, right), left);
            let dy = _mm256_add_pd(_mm256_fmadd_pd(neg_two, center, down), up);
            let value = _mm256_add_pd(
                _mm256_add_pd(center, _mm256_mul_pd(rx, dx)),
                _mm256_mul_pd(ry, dy),
            );
            _mm256_storeu_pd(out.as_mut_ptr().add(x), value);
            x += 4;
        }
    }
    x
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn heat_neon(
    above: &[f64],
    row: &[f64],
    below: &[f64],
    out: &mut [f64],
    rx: f64,
    ry: f64,
) -> usize {
    use std::arch::aarch64::vaddq_f64;
    use std::arch::aarch64::vfmaq_n_f64;
    use std::arch::aarch64::vld1q_f64;
    use std::arch::aarch64::vmulq_n_f64;
    use std::arch::aarch64::vst1q_f64;
    let mut x = 1;
    // SAFETY: x+2 < width bounds both lanes and their left and right neighbors.
    unsafe {
        while x + 2 < row.len() {
            let center = vld1q_f64(row.as_ptr().add(x));
            let dx = vaddq_f64(
                vfmaq_n_f64(vld1q_f64(row.as_ptr().add(x + 1)), center, -2.0),
                vld1q_f64(row.as_ptr().add(x - 1)),
            );
            let dy = vaddq_f64(
                vfmaq_n_f64(vld1q_f64(below.as_ptr().add(x)), center, -2.0),
                vld1q_f64(above.as_ptr().add(x)),
            );
            let value = vaddq_f64(vaddq_f64(center, vmulq_n_f64(dx, rx)), vmulq_n_f64(dy, ry));
            vst1q_f64(out.as_mut_ptr().add(x), value);
            x += 2;
        }
    }
    x
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stencil_tails_leave_boundaries_unchanged() {
        let row: [f64; 39] = std::array::from_fn(|i| ((i * i + 1) as f64) * 0.3);
        let above = row.map(|r| r * 0.3);
        let below = row.map(|r| r * 0.6);
        for n in [2, 3, 10, 17, 38, 39] {
            let mut out = [-99.0; 39];
            let mut want = out;
            heat_row(&above[..n], &row[..n], &below[..n], &mut out[..n], 0.1, 0.2);
            for i in 1..n - 1 {
                let x = (-2.0_f64).mul_add(row[i], row[i + 1]) + row[i - 1];
                let y = (-2.0_f64).mul_add(row[i], below[i]) + above[i];
                want[i] = row[i] + 0.1 * x + 0.2 * y;
            }
            assert_eq!(out, want);
            wave_row_1d(&mut out[..n], &above[..n], &row[..n], 0.33, 0.43);
            wave_row_1d_loop(&mut want[1..n - 1], &above[1..n - 1], &row[..n], 0.33, 0.43);
            assert_eq!(out, want);
        }
    }
}
