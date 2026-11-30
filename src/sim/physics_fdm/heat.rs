//! Fixed-boundary 2D heat evolution. The initial field is retained until a device run succeeds.

use crate::backend::device::Device;
use crate::backend::device::DeviceError;
use crate::backend::device::KernelBuilder;
use crate::backend::device::KernelIr;
use crate::backend::device::KernelOp;
use crate::backend::device::field;
use crate::backend::tape::Cmp;
use crate::kernels::par;
use crate::kernels::simd;

/// Builds a stencil for a row-major rectangle. Coefficients are launch parameters
/// so a device can reuse its compiled pipeline for this width and any diffusivity.
fn kernel(width: usize) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(1, 2);
    let w = b.idx(width as i64);
    let one = b.idx(1);
    let zero = b.idx(0);
    let i = b.push(KernelOp::Row);
    let len = b.push(KernelOp::Rows);
    let x = b.push(KernelOp::IMod(i, w));
    let far_x = b.push(KernelOp::ISub(w, one));
    let far_y = b.push(KernelOp::ISub(len, w));
    let after_left = b.push(KernelOp::ICmp(Cmp::Gt, x, zero));
    let before_right = b.push(KernelOp::ICmp(Cmp::Lt, x, far_x));
    let after_top = b.push(KernelOp::ICmp(Cmp::Ge, i, w));
    let before_bottom = b.push(KernelOp::ICmp(Cmp::Lt, i, far_y));
    let inside_x = b.push(KernelOp::Mul(after_left, before_right));
    let inside_y = b.push(KernelOp::Mul(after_top, before_bottom));
    let inside = b.push(KernelOp::Mul(inside_x, inside_y));
    let center = b.push(KernelOp::Input(0));
    let two = b.num(2.0);
    let twice = b.push(KernelOp::Mul(two, center));
    let mut value = center;
    for (stride, parameter) in [(one, 0), (w, 1)] {
        let plus = b.push(KernelOp::IAdd(i, stride));
        let minus = b.push(KernelOp::ISub(i, stride));
        // A boundary cell selects its center for both addresses.
        let hi = b.push(KernelOp::Select(inside, plus, i));
        let lo = b.push(KernelOp::Select(inside, minus, i));
        let forward = b.push(KernelOp::Load(0, hi));
        let backward = b.push(KernelOp::Load(0, lo));
        let diff = b.push(KernelOp::Sub(forward, twice));
        let lap = b.push(KernelOp::Add(diff, backward));
        let r = b.push(KernelOp::Param(parameter));
        let delta = b.push(KernelOp::Mul(r, lap));
        value = b.push(KernelOp::Add(value, delta));
    }
    let value = b.push(KernelOp::Select(inside, value, center));
    b.finish(vec![value])
}

fn device_field(
    device: &dyn Device,
    initial: &[f64],
    width: usize,
    rx: f64,
    ry: f64,
    steps: usize,
) -> Option<Vec<f64>> {
    let stable = rx >= 0.0 && ry >= 0.0 && rx + ry <= 0.5;
    let within_range = i32::try_from(initial.len().checked_add(width)?).is_ok();
    if !(stable
        && within_range
        && field::representable(device, initial)
        && field::representable(device, &[rx, ry]))
    {
        return None;
    }
    let ir = kernel(width).ok()?;
    let result = field::evolve_fields(device, &ir, initial, &[rx, ry], steps).ok()?;
    result.iter().all(|x| x.is_finite()).then_some(result)
}

pub(super) fn advance(
    field: &mut Vec<f64>,
    width: usize,
    height: usize,
    rx: f64,
    ry: f64,
    steps: usize,
    device: Option<&dyn Device>,
) {
    if steps == 0 || width < 3 || height < 3 {
        return;
    }
    // Only a selected GPU may take this path. Small solves do not amortise
    // transfer/dispatch; a CPU-only source grant never selects that backend.
    if let Some(device) = device
        && field::eligible(device, field.len(), 1, steps)
        && let Some(mut values) = device_field(device, field, width, rx, ry, steps)
    {
        // Keep the original Dirichlet data bit-for-bit, including on an
        // emulated-f64 device whose upload rounds to a pair of f32 values.
        values[..width].copy_from_slice(&field[..width]);
        let last = field.len() - width;
        values[last..].copy_from_slice(&field[last..]);
        for y in 1..height - 1 {
            values[y * width] = field[y * width];
            values[(y + 1) * width - 1] = field[(y + 1) * width - 1];
        }
        *field = values;
        return;
    }
    let mut next = field.clone();
    let slab = (8192 / width).max(1) * width;
    for _ in 0..steps {
        par::for_chunks_mut(
            &mut next[width..(height - 1) * width],
            slab,
            4,
            |tile, rows| {
                for (y, dst) in rows.chunks_exact_mut(width).enumerate() {
                    let start = tile * slab + y * width;
                    simd::stencil::heat_row(
                        &field[start..start + width],
                        &field[start + width..start + 2 * width],
                        &field[start + 2 * width..start + 3 * width],
                        dst,
                        rx,
                        ry,
                    );
                }
            },
        );
        std::mem::swap(field, &mut next);
    }
}

#[cfg(test)]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "test setup requires a valid fixture"
)]
mod tests {
    use super::*;
    use crate::backend::device::CpuDevice;
    use crate::backend::device::DeviceKind;
    use crate::backend::device::Dtype;

    fn initial(
        width: usize,
        height: usize,
    ) -> Vec<f64> {
        (0..width * height)
            .map(|i| (i as f64 * 0.021).sin() + ((i / width) as f64 * 0.13).cos())
            .collect()
    }

    fn reference(
        source: &[f64],
        width: usize,
        height: usize,
        rx: f64,
        ry: f64,
        steps: usize,
    ) -> Vec<f64> {
        let mut a = source.to_vec();
        let mut b = a.clone();
        for _ in 0..steps {
            for y in 1..height - 1 {
                for x in 1..width - 1 {
                    let i = y * width + x;
                    let dx = (-2.0_f64).mul_add(a[i], a[i + 1]) + a[i - 1];
                    let dy = (-2.0_f64).mul_add(a[i], a[i + width]) + a[i - width];
                    b[i] = a[i] + rx * dx + ry * dy;
                }
            }
            std::mem::swap(&mut a, &mut b);
        }
        a
    }

    #[test]
    fn host_rows_match_the_scalar_stencil_at_vector_tails_and_fixed_edges() {
        for width in [1, 2, 3, 5, 6, 7, 10, 19, 33, 133] {
            let height = 13;
            let initial = initial(width, height);
            for steps in [0, 1, 2, 5] {
                let expected = reference(&initial, width, height, 0.07, 0.21, steps);
                let mut actual = initial.clone();
                advance(&mut actual, width, height, 0.07, 0.21, steps, None);
                assert_eq!(actual, expected);
            }
        }
    }

    #[test]
    fn resident_stencil_matches_reference_for_odd_and_even_step_counts() {
        let device = CpuDevice::sequential();
        let (w, h) = (13, 9);
        let initial = initial(w, h);
        for steps in [1, 2, 11] {
            let actual = device_field(&device, &initial, w, 0.12, 0.19, steps).unwrap();
            assert_eq!(actual, reference(&initial, w, h, 0.12, 0.19, steps));
        }
        assert!(device_field(&device, &initial, w, 0.4, 0.4, 1).is_none());
        assert!(device_field(&device, &[f64::NAN; 12], 4, 0.1, 0.2, 1).is_none());
    }

    #[test]
    fn field_stays_on_device_and_a_failed_step_restarts_from_initial_values() {
        use crate::backend::device::Buffer;
        use crate::backend::device::CompiledKernel;
        use crate::backend::device::DeviceInfo;
        use crate::backend::device::GpuApi;
        use std::sync::Arc;
        use std::sync::Mutex;

        struct Trace {
            cpu: CpuDevice,
            info: DeviceInfo,
            events: Mutex<Vec<&'static str>>,
            fail: bool,
        }

        impl Device for Trace {
            fn uid(&self) -> u64 {
                self.cpu.uid()
            }

            fn info(&self) -> &DeviceInfo {
                &self.info
            }

            fn alloc(
                &self,
                len: usize,
                dtype: Dtype,
            ) -> Result<Buffer, DeviceError> {
                self.events.lock().unwrap().push("allocate");
                self.cpu.alloc(len, dtype)
            }

            fn upload(
                &self,
                host: &[f64],
                dtype: Dtype,
            ) -> Result<Buffer, DeviceError> {
                self.events.lock().unwrap().push("upload");
                self.cpu.upload(host, dtype)
            }

            fn download(
                &self,
                buffer: &Buffer,
                out: &mut [f64],
            ) -> Result<(), DeviceError> {
                self.events.lock().unwrap().push("download");
                self.cpu.download(buffer, out)
            }

            fn compile(
                &self,
                ir: &KernelIr,
            ) -> Result<Arc<dyn CompiledKernel>, DeviceError> {
                self.events.lock().unwrap().push("compile");
                self.cpu.compile(ir)
            }

            fn launch(
                &self,
                kernel: &dyn CompiledKernel,
                rows: usize,
                src: &Buffer,
                params: &[f64],
                dst: &mut Buffer,
            ) -> Result<(), DeviceError> {
                let mut events = self.events.lock().unwrap();
                if self.fail && events.last() == Some(&"step") {
                    events.push("fail");
                    return Err(DeviceError::Backend("test device stopped".into()));
                }
                events.push("step");
                drop(events);
                self.cpu.launch(kernel, rows, src, params, dst)
            }
        }

        let (w, h) = (129, 128);
        let seed = initial(w, h);
        let config = super::super::FdmSolverConfig2D {
            width: w,
            height: h,
            dx: 1.0,
            dy: 2.0,
            dt: 0.2,
            steps: 4,
        };
        let expected = reference(&seed, w, h, 0.2, 0.05, 4);
        for fail in [false, true] {
            let cpu = CpuDevice::sequential();
            let mut info = cpu.info().clone();
            info.kind = DeviceKind::Gpu(GpuApi::Wgpu);
            let trace = Arc::new(Trace {
                cpu,
                info,
                events: Mutex::default(),
                fail,
            });
            let backend = Arc::new(crate::backend::device::DeviceBackend::new(trace.clone()));
            let actual = crate::backend::with_backend(backend, || {
                super::super::solve_heat_equation_2d(&config, 1.0, |x, y| seed[y * w + x])
            });
            assert_eq!(actual.as_slice(), expected);
            let events = trace.events.lock().unwrap().clone();
            if fail {
                assert_eq!(events, ["compile", "upload", "allocate", "step", "fail"]);
            } else {
                assert_eq!(
                    events,
                    [
                        "compile", "upload", "allocate", "step", "step", "step", "step", "download"
                    ]
                );
            }
        }
    }

    #[cfg(feature = "gpu-wgpu")]
    #[test]
    fn selected_gpu_advances_a_rectangular_field_and_keeps_the_boundary_exact() {
        let devices = crate::backend::device::gpu::probe();
        let Some(device) = devices.first() else {
            eprintln!("no wgpu adapter; skipping fixed-boundary heat test");
            return;
        };
        let (w, h) = (193, 97);
        let seed = initial(w, h);
        let steps = 7;
        let expected = reference(&seed, w, h, 0.07, 0.23, steps);
        let device_result = device_field(&**device, &seed, w, 0.07, 0.23, steps)
            .expect("hardware stencil supported");
        let mut actual = seed;
        advance(&mut actual, w, h, 0.07, 0.23, steps, Some(&**device));
        for (i, (&a, &e)) in actual.iter().zip(&expected).enumerate() {
            if i < w || i >= (h - 1) * w || i % w == 0 || i % w == w - 1 {
                assert_eq!(a.to_bits(), e.to_bits());
            } else {
                assert_eq!(a.to_bits(), device_result[i].to_bits());
                assert!(
                    (a - e).abs() < 2e-11,
                    "GPU heat error at {i}: {a} versus {e}"
                );
            }
        }
        {
            let _restricted = crate::backend::restrict_to_source(false);
            let mut cpu_only = initial(w, h);
            advance(&mut cpu_only, w, h, 0.07, 0.23, steps, Some(&**device));
            assert_eq!(cpu_only, expected);
        }
        if device.info().emulated_f64 {
            let mut extreme = vec![1e100; w * h];
            extreme[w + 1] *= 2.;
            let expected = reference(&extreme, w, h, 0.07, 0.23, steps);
            advance(&mut extreme, w, h, 0.07, 0.23, steps, Some(&**device));
            assert_eq!(extreme, expected);
        }
        println!("gpu heat test device: {}", device.info().name);
    }
}
