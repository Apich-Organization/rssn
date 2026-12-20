//! Tensor real-axis FFTs. Each lane stays in its own complex transform,
//! keeping channels with very different dynamic ranges independent.

use super::Complex;
use super::Fft;
use super::direction;
use super::fft_plan;
use super::fft_scratch_for;
use super::par;
use crate::kernels::reuse::Scratch;
use crate::kernels::reuse::global_pool;
use crate::kernels::transforms::IrfftPlan;
use crate::kernels::transforms::normalize_tiny_lane;
use crate::kernels::transforms::unpack_even;

struct Workspace<'a> {
    plan: &'a dyn Fft<f64>,
    buffer: Scratch<'static, Complex>,
    scratch: Scratch<'static, Complex>,
}

impl<'a> Workspace<'a> {
    fn new(plan: &'a dyn Fft<f64>) -> Self {
        let size = plan.get_inplace_scratch_len();
        let mut scratch = fft_scratch_for(size);
        scratch.resize(size, Complex::ZERO);
        Self {
            plan,
            buffer: fft_scratch_for(plan.len()),
            scratch,
        }
    }

    fn transform(&mut self) {
        if self.buffer.len() > 1 {
            self.plan
                .process_with_scratch(&mut self.buffer, &mut self.scratch);
        }
    }
}

pub(super) fn forward(
    input: &[f64],
    n: usize,
    inner: usize,
) -> Result<Vec<Complex>, String> {
    let keep = n / 2 + 1;
    let mut output = Vec::new();
    let len = (input.len() / n) * keep;
    output
        .try_reserve_exact(len)
        .map_err(|_| "tensor is too large".to_string())?;
    output.resize(len, Complex::ZERO);
    let even = n.is_multiple_of(2);
    let m = if even { n / 2 } else { n };
    let plan = fft_plan(m, direction(false));
    let twiddles = even.then(|| global_pool().real_fft_twiddles(m));
    lanes(
        input,
        &mut output,
        inner,
        n,
        keep,
        plan.as_ref(),
        |samples, bins, work| {
            work.buffer.clear();
            if even {
                work.buffer.extend(
                    samples
                        .as_chunks::<2>()
                        .0
                        .iter()
                        .map(|&[a, b]| Complex::new(a, b)),
                );
            } else {
                work.buffer
                    .extend(samples.iter().map(|&v| Complex::new(v, 0.0)));
            }
            let restore = normalize_tiny_lane(&mut work.buffer);
            work.transform();
            if let Some(twiddles) = &twiddles {
                unpack_even(&work.buffer, twiddles, bins);
            } else {
                bins.copy_from_slice(&work.buffer[..keep]);
            }
            if let Some(scale) = restore {
                crate::kernels::simd::complex_scale_in_place(scale, bins);
            }
        },
    );
    Ok(output)
}

pub(super) fn inverse(
    input: &[Complex],
    output: &mut [f64],
    n: usize,
    inner: usize,
) -> Result<(), String> {
    let real = IrfftPlan::new(n).map_err(|_| "tensor is too large".to_string())?;
    let plan = fft_plan(real.fft_len(), direction(true));
    let norm = (real.fft_len() as f64).recip();
    lanes(
        input,
        output,
        inner,
        real.spectrum_len(),
        n,
        plan.as_ref(),
        |bins, samples, work| {
            if let Some(scale) = real.prepare(bins, samples) {
                real.pack(bins, &mut work.buffer, scale);
                work.transform();
                // The FFT normalisation must precede restoration of any
                // power-of-two input scaling, just as for one real lane.
                crate::kernels::simd::complex_scale_in_place(norm, &mut work.buffer);
                real.scatter(&work.buffer, samples, scale.recip());
            }
        },
    );
    Ok(())
}

// Split on whole outer blocks when possible. For one or a few wide
// blocks, give workers disjoint column ranges of each destination row.
// Only slice descriptors are partitioned, never a tensor-sized transpose.
fn lanes<I, O, F>(
    input: &[I],
    output: &mut [O],
    inner: usize,
    read: usize,
    write: usize,
    plan: &dyn Fft<f64>,
    transform: F,
) where
    I: Copy + Default + Sync,
    O: Copy + Default + Send,
    F: Fn(&[I], &mut [O], &mut Workspace<'_>) + Sync,
{
    let src = read * inner;
    let dst = write * inner;
    let extent = read.max(write);
    let outer = input.len() / src;
    let blocks = (32_768 / (extent * inner)).max(1);
    let parallel = outer * inner * extent >= 262_144;
    // Keep a small tile of adjacent columns hot across gather and scatter.
    let tile = (4096 / extent).clamp(1, 16).min(inner);
    let strided = |source: &[I],
                   first: usize,
                   width: usize,
                   work: &mut Workspace<'_>,
                   gathered: &mut [I],
                   result: &mut [O],
                   scatter: &mut dyn FnMut(usize, usize, &[O])| {
        for offset in (0..width).step_by(tile) {
            let count = tile.min(width - offset);
            let start = first + offset;
            let gathered = &mut gathered[..count * read];
            let result = &mut result[..count * write];
            for (i, row) in source.chunks_exact(inner).enumerate() {
                for (lane, &value) in gathered.chunks_exact_mut(read).zip(&row[start..]) {
                    lane[i] = value;
                }
            }
            for (lane, out) in gathered
                .chunks_exact(read)
                .zip(result.chunks_exact_mut(write))
            {
                transform(lane, out, work);
            }
            scatter(offset, count, result);
        }
    };
    if parallel && outer < 4 && inner >= 32 && crate::execution::should_split(inner, 32) {
        let stripe = (32_768 / extent).clamp(16, inner.div_ceil(2));
        for (source, target) in input.chunks_exact(src).zip(output.chunks_exact_mut(dst)) {
            let mut bands = (0..inner.div_ceil(stripe))
                .map(|_| Vec::with_capacity(write))
                .collect::<Vec<_>>();
            for row in target.chunks_exact_mut(inner) {
                for (band, segment) in bands.iter_mut().zip(row.chunks_mut(stripe)) {
                    band.push(segment);
                }
            }
            par::for_chunks_mut(&mut bands, 1, 2, |index, band| {
                let rows = &mut band[0];
                strided(
                    source,
                    index * stripe,
                    rows[0].len(),
                    &mut Workspace::new(plan),
                    &mut vec![I::default(); tile * read],
                    &mut vec![O::default(); tile * write],
                    &mut |offset, count, result| {
                        scatter_tile(
                            rows.iter_mut().map(|row| &mut **row),
                            offset,
                            count,
                            result,
                            write,
                        );
                    },
                );
            });
        }
        return;
    }
    let batch = |index: usize, target: &mut [O]| {
        let source = &input[index * blocks * src..];
        let mut work = Workspace::new(plan);
        if inner == 1 {
            for (lane, out) in source
                .chunks_exact(read)
                .zip(target.chunks_exact_mut(write))
            {
                transform(lane, out, &mut work);
            }
            return;
        }
        let mut gathered = vec![I::default(); tile * read];
        let mut result = vec![O::default(); tile * write];
        for (source, target) in source.chunks_exact(src).zip(target.chunks_exact_mut(dst)) {
            strided(
                source,
                0,
                inner,
                &mut work,
                &mut gathered,
                &mut result,
                &mut |offset, count, result| {
                    scatter_tile(target.chunks_exact_mut(inner), offset, count, result, write);
                },
            );
        }
    };
    if parallel {
        par::for_chunks_mut(output, blocks * dst, 2, batch);
    } else {
        batch(0, output);
    }
}

fn scatter_tile<'a, T: Copy + 'a>(
    rows: impl Iterator<Item = &'a mut [T]>,
    offset: usize,
    count: usize,
    result: &[T],
    write: usize,
) {
    for (i, row) in rows.enumerate() {
        for (slot, lane) in row[offset..offset + count]
            .iter_mut()
            .zip(result.chunks_exact(write))
        {
            *slot = lane[i];
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::kernels::fft::Complex;
    use crate::kernels::fft::Norm;
    use crate::kernels::fft::fft_axes;
    use crate::kernels::fft::irfft_axes;
    use crate::kernels::fft::rfft_axes;

    #[test]
    fn packed_tensor_axes_match_complex_fft() {
        for n in [1, 2, 5, 6, 11, 16] {
            for inner in [1, 3, 19] {
                let shape = [3, n, inner];
                let axes = [2, 0, 1];
                let input = (0..3 * n * inner)
                    .map(|j| (j as f64 * 0.39).sin() + (j as f64 * 0.23).cos())
                    .collect::<Vec<_>>();
                let embedded = input
                    .iter()
                    .map(|&x| Complex::new(x, 0.0))
                    .collect::<Vec<_>>();
                let reference = fft_axes(&embedded, &shape, &axes, false, Norm::Backward).unwrap();
                let (half, half_shape) = rfft_axes(&input, &shape, &axes).unwrap();
                let keep = n / 2 + 1;
                assert_eq!(half_shape, [3, keep, inner]);
                for (got, original) in half
                    .chunks_exact(keep * inner)
                    .zip(reference.chunks_exact(n * inner))
                {
                    for (a, b) in got.iter().zip(original) {
                        assert!((*a - *b).norm() < 1e-10);
                    }
                }
                let (recovered, full_shape) = irfft_axes(&half, &half_shape, &axes, n).unwrap();
                assert_eq!(full_shape, shape);
                for (a, b) in recovered.iter().zip(input) {
                    assert!((*a - b).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn forward_preserves_subnormal_impulses_in_strided_lanes() {
        let tiny = f64::from_bits(1);
        for n in [4, 7, 8, 15, 16] {
            let mut input = vec![0.0; 2 * n];
            input[0] = tiny;
            input[1] = 1.0;
            let (bins, _) = rfft_axes(&input, &[n, 2], &[0]).unwrap();
            let scalar = crate::kernels::transforms::rfft(
                &input.iter().step_by(2).copied().collect::<Vec<_>>(),
            );
            for (pair, bin) in bins.chunks_exact(2).zip(scalar) {
                assert_eq!(pair[0], Complex::new(tiny, 0.0));
                assert_eq!(bin, pair[0]);
                assert!((pair[1] - 1.0).norm() < 1e-13);
            }
        }
    }

    #[test]
    fn inverse_tensor_scales_lanes_independently() {
        let tiny = f64::from_bits(1);
        for n in [2_usize, 7, 8] {
            let keep = n / 2 + 1;
            let mut half = [
                Complex::new(f64::MAX, 0.0),
                Complex::new(tiny, 0.0),
                Complex::new(1.0, 0.0),
            ]
            .repeat(keep);
            for edge in [0, n / 2] {
                if edge == 0 || n.is_multiple_of(2) {
                    for bin in &mut half[edge * 3..edge * 3 + 3] {
                        bin.im = f64::NAN;
                    }
                }
            }
            let (samples, _) = irfft_axes(&half, &[keep, 3], &[0], n).unwrap();
            assert_eq!(samples[0].to_bits(), f64::MAX.to_bits());
            assert_eq!(samples[1].to_bits(), tiny.to_bits());
            assert!((samples[2] - 1.0).abs() < 1e-13);
            assert!(samples[3..].iter().all(|v| v.abs() < 1e-13));
        }
    }

    #[test]
    fn real_axis_parallel_tiles_cover_ragged_edges() {
        // A single wide block, then many contiguous blocks. Only the
        // selected axis is transformed, so an impulse at zero gives flat bins.
        for (outer, n, inner) in [(1, 64, 4099), (4099, 65, 1)] {
            let mut signal = vec![0.0; outer * n * inner];
            for (j, block) in signal.chunks_exact_mut(n * inner).enumerate() {
                for (k, sample) in block[..inner].iter_mut().enumerate() {
                    *sample = ((j + k) % 29) as f64;
                }
            }
            let (half, shape) = rfft_axes(&signal, &[outer, n, inner], &[1]).unwrap();
            for (j, bins) in half.chunks_exact((n / 2 + 1) * inner).enumerate() {
                for (k, bin) in bins.iter().enumerate() {
                    assert!((*bin - ((j + k % inner) % 29) as f64).norm() < 1e-11);
                }
            }
            let (samples, _) = irfft_axes(&half, &shape, &[1], n).unwrap();
            for (a, b) in samples.iter().zip(signal) {
                assert!((*a - b).abs() < 1e-11);
            }
        }
    }
}
