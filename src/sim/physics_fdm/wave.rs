//! Fixed-face leapfrog wave stencils. The second device column is the newest time level.

use super::DirichletWave;
use super::WaveBox;
use crate::backend::device::Device;
use crate::backend::device::DeviceError;
use crate::backend::device::KernelBuilder;
use crate::backend::device::KernelIr;
use crate::backend::device::KernelOp;
use crate::backend::device::field;
use crate::backend::tape::Cmp;

/// Bound each neighbor address before loading it, including on faces and corners.
fn kernel<const VOLUME: bool>(grid: WaveBox<VOLUME>) -> Result<KernelIr, DeviceError> {
    let dim = if VOLUME { 3 } else { 2 };
    let mut b = KernelBuilder::new(2, dim);
    let zero = b.idx(0);
    let one = b.idx(1);
    let row = b.push(KernelOp::Row);
    let nx = b.idx(grid.n[0] as i64);
    let ny = b.idx(grid.n[1] as i64);
    let plane = b.idx((grid.n[0] * grid.n[1]) as i64);
    let x = b.push(KernelOp::IMod(row, nx));
    let yz = b.push(KernelOp::IDiv(row, nx));
    let y = if VOLUME {
        b.push(KernelOp::IMod(yz, ny))
    } else {
        yz
    };
    let mut inside = b.num(1.0);
    for (coord, extent) in [(x, nx), (y, ny)] {
        let last = b.push(KernelOp::ISub(extent, one));
        let lo = b.push(KernelOp::ICmp(Cmp::Gt, coord, zero));
        let hi = b.push(KernelOp::ICmp(Cmp::Lt, coord, last));
        let inner = b.push(KernelOp::Mul(lo, hi));
        inside = b.push(KernelOp::Mul(inside, inner));
    }
    if VOLUME {
        let rows = b.push(KernelOp::Rows);
        let last = b.push(KernelOp::ISub(rows, plane));
        let lo = b.push(KernelOp::ICmp(Cmp::Ge, row, plane));
        let hi = b.push(KernelOp::ICmp(Cmp::Lt, row, last));
        let inner = b.push(KernelOp::Mul(lo, hi));
        inside = b.push(KernelOp::Mul(inside, inner));
    }
    let current = b.push(KernelOp::Input(1));
    let previous = b.push(KernelOp::Input(0));
    let twice = b.push(KernelOp::Add(current, current));
    let mut value = b.push(KernelOp::Sub(twice, previous));
    for (axis, &stride) in [one, nx, plane][..dim].iter().enumerate() {
        let up = b.push(KernelOp::IAdd(row, stride));
        let down = b.push(KernelOp::ISub(row, stride));
        let up = b.push(KernelOp::Select(inside, up, row));
        let down = b.push(KernelOp::Select(inside, down, row));
        let plus = b.push(KernelOp::Load(1, up));
        let minus = b.push(KernelOp::Load(1, down));
        let diff = b.push(KernelOp::Sub(plus, twice));
        let lap = b.push(KernelOp::Add(diff, minus));
        let c2 = b.push(KernelOp::Param(axis as u32));
        let term = b.push(KernelOp::Mul(c2, lap));
        value = b.push(KernelOp::Add(value, term));
    }
    let face = b.num(0.0);
    let next = b.push(KernelOp::Select(inside, value, face));
    b.finish(vec![current, next])
}

pub(super) fn device_displacement<const VOLUME: bool>(
    solver: &DirichletWave<VOLUME>,
    device: &dyn Device,
    steps: usize,
) -> Option<Vec<f64>> {
    let grid = solver.grid;
    let c2 = &grid.courant2[..if VOLUME { 3 } else { 2 }];
    if !c2.iter().all(|&x| x >= 0.0)
        || c2.iter().sum::<f64>() > 1.0
        || !field::representable(device, c2)
        || !field::representable(device, &solver.previous)
        || !field::representable(device, &solver.current)
    {
        return None;
    }
    let ir = kernel(grid).ok()?;
    let len = solver.current.len();
    let mut packed = Vec::with_capacity(len * 2);
    packed.extend_from_slice(&solver.previous);
    packed.extend_from_slice(&solver.current);
    let mut result = field::evolve_fields(device, &ir, &packed, c2, steps).ok()?;
    let final_state = result.split_off(len);
    final_state
        .iter()
        .all(|v| v.is_finite())
        .then_some(final_state)
}

// Equal-length slices expose independent, contiguous x lanes to the LLVM
// vectorizer. The older time level can be overwritten in place.
#[inline(always)]
fn interior<const VOLUME: bool>(
    rows: [&[f64]; 5],
    out: &mut [f64],
    c2: [f64; 3],
) {
    let [center, above, below, back, front] = rows;
    let nx = center.len();
    let out = &mut out[1..nx - 1];
    let left = &center[..nx - 2];
    let right = &center[2..nx];
    let center = &center[1..nx - 1];
    let above = &above[1..nx - 1];
    let below = &below[1..nx - 1];
    let back = &back[1..nx - 1];
    let front = &front[1..nx - 1];
    for (x, dst) in out.iter_mut().enumerate() {
        let u = center[x];
        let lap_x = (-2.0_f64).mul_add(u, right[x]) + left[x];
        let lap_y = (-2.0_f64).mul_add(u, below[x]) + above[x];
        let v = 2.0_f64.mul_add(u, -*dst) + c2[0] * lap_x + c2[1] * lap_y;
        *dst = if VOLUME {
            v + c2[2] * ((-2.0_f64).mul_add(u, front[x]) + back[x])
        } else {
            v
        };
    }
}

#[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
#[cfg_attr(target_arch = "x86_64", target_feature(enable = "avx2,fma"))]
#[cfg_attr(target_arch = "aarch64", target_feature(enable = "neon"))]
fn vector<const VOLUME: bool>(
    rows: [&[f64]; 5],
    out: &mut [f64],
    c2: [f64; 3],
) {
    interior::<VOLUME>(rows, out, c2);
}

pub(super) fn advance_row<const VOLUME: bool>(
    grid: WaveBox<VOLUME>,
    current: &[f64],
    start: usize,
    out: &mut [f64],
) {
    let nx = grid.n[0];
    let plane = if VOLUME { nx * grid.n[1] } else { 0 };
    let row = |p| &current[p..p + nx];
    let rows = [
        row(start),
        row(start - nx),
        row(start + nx),
        row(start - plane),
        row(start + plane),
    ];
    #[cfg(any(target_arch = "x86_64", target_arch = "aarch64"))]
    if crate::kernels::simd::has_avx2_or_neon() {
        // SAFETY: the CPU probe covers this architecture's vector features.
        #[allow(unsafe_code, reason = "runtime-checked SIMD boundary")]
        unsafe {
            vector::<VOLUME>(rows, out, grid.courant2);
        }
        return;
    }
    #[cfg(target_arch = "riscv64")]
    if crate::kernels::simd::has_rvv() {
        // SAFETY: V is present and all five inputs and the output cover nx entries.
        #[allow(unsafe_code, reason = "runtime-checked SIMD boundary")]
        unsafe {
            crate::kernels::simd::lanes::stencil::<true, VOLUME>(
                rows,
                &mut out[..nx],
                grid.courant2,
            );
        }
        return;
    }
    interior::<VOLUME>(rows, out, grid.courant2);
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

    fn wave<const VOLUME: bool>(n: [usize; 3]) -> DirichletWave<VOLUME> {
        let grid = WaveBox {
            n,
            courant2: [0.07, 0.11, if VOLUME { 0.19 } else { 0.0 }],
        };
        let mut data = grid.sample(|x, y, z| ((x * 17 + y * 11 + z * 7) as f64 * 0.037).sin());
        grid.project(&mut data);
        DirichletWave::new(grid, data, None, 0.2)
    }

    fn scalar<const VOLUME: bool>(
        solver: &DirichletWave<VOLUME>,
        steps: usize,
    ) -> Vec<f64> {
        let mut current = solver.current.clone();
        let mut previous = solver.previous.to_vec();
        let grid = solver.grid;
        for _ in 0..steps {
            grid.update_interior(&mut previous, |p, old| {
                let [x, y, z] = grid.terms(&current, p);
                let v = 2.0_f64.mul_add(current[p], -old) + x + y;
                if VOLUME { v + z } else { v }
            });
            std::mem::swap(&mut previous, &mut current);
        }
        current
    }

    fn compare<const VOLUME: bool>(
        n: [usize; 3],
        steps: usize,
        device: &dyn Device,
        tol: f64,
    ) {
        let mut solver = wave::<VOLUME>(n);
        let expected = scalar(&solver, steps);
        let actual = device_displacement(&solver, device, steps).unwrap();
        for _ in 0..steps {
            solver.advance();
        }
        assert_eq!(solver.current, expected);
        for (i, (&v, &r)) in actual.iter().zip(&expected).enumerate() {
            let [nx, ny, nz] = n;
            let (x, y, z) = (i % nx, (i / nx) % ny, i / (nx * ny));
            if x == 0 || x + 1 == nx || y == 0 || y + 1 == ny || (VOLUME && (z == 0 || z + 1 == nz))
            {
                assert_eq!(v, 0.0);
            }
            assert!((v - r).abs() <= tol, "row {i}: {v} versus {r}");
        }
    }

    #[test]
    fn host_rows_and_two_time_levels_match_scalar_faces_and_tails() {
        let device = CpuDevice::sequential();
        for nx in [3, 4, 7, 10, 21, 34] {
            for steps in [1, 2, 5] {
                compare::<false>([nx, 7, 1], steps, &device, 0.0);
                compare::<true>([nx, 6, 5], steps, &device, 0.0);
            }
        }
        let mut solver = wave::<false>([5, 7, 1]);
        solver.grid.courant2[0] = 1.1;
        assert!(device_displacement(&solver, &device, 4).is_none());
    }

    #[cfg(feature = "gpu-wgpu")]
    #[test]
    fn wgpu_wave_propagates_two_time_levels_in_two_and_three_dimensions() {
        use super::super::FdmSolverConfig2D;
        use super::super::FdmSolverConfig3D;
        use super::super::solve_wave_equation_2d;
        use super::super::solve_wave_equation_3d;
        use crate::backend::device::DeviceBackend;
        use std::sync::Arc;

        let Some(device) = crate::backend::device::gpu::probe().into_iter().next() else {
            eprintln!("no wgpu adapter; skipping fixed wave test");
            return;
        };
        compare::<false>([131, 127, 1], 9, &*device, 1e-9);
        compare::<true>([33, 27, 21], 8, &*device, 1e-9);
        let run = || {
            let mesh = FdmSolverConfig2D {
                width: 131,
                height: 127,
                dx: 0.7,
                dy: 1.1,
                dt: 0.2,
                steps: 9,
            };
            let a =
                solve_wave_equation_2d(&mesh, 1.0, |x, y| ((17 * x + 11 * y) as f64 * 0.037).sin());
            let mesh = FdmSolverConfig3D {
                width: 33,
                height: 27,
                depth: 21,
                dx: 0.7,
                dy: 1.1,
                dz: 0.9,
                dt: 0.2,
                steps: 8,
            };
            let b = solve_wave_equation_3d(&mesh, 1.0, |x, y, z| {
                ((17 * x + 11 * y + 7 * z) as f64 * 0.037).sin()
            });
            [a, b]
        };
        let cpu = Arc::new(DeviceBackend::new(Arc::new(CpuDevice::sequential())));
        let reference = crate::backend::with_backend(cpu, run);
        let selected = Arc::new(DeviceBackend::new(device.clone()));
        let result = crate::backend::with_backend(selected, run);
        for (a, b) in reference.iter().zip(&result) {
            assert!(
                a.as_slice()
                    .iter()
                    .zip(b.as_slice())
                    .all(|(x, y)| (x - y).abs() < 1e-9)
            );
        }
        println!("gpu fixed wave test device: {}", device.info().name);
    }
}
