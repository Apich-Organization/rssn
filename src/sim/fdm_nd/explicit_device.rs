//! Snapshot-producing explicit diffusion and advection on Cartesian grids. Fixed faces retain
//! their initialized samples. Periodic faces wrap over all nodes of the axis.
use super::BoundaryCondition;
use crate::backend::device::Device;
use crate::backend::device::DeviceError;
use crate::backend::device::KernelBuilder;
use crate::backend::device::KernelIr;
use crate::backend::device::KernelOp;
use crate::backend::device::field;
use crate::backend::device::field::ResidentFields;
use crate::backend::tape::Cmp;

/// Preserve the arithmetic order of the three public stencil conventions.
#[derive(Clone, Copy, Debug)]
pub(super) enum Stencil {
    /// (left - 2 center + right) times the reciprocal squared spacing.
    Line,
    /// Sum four neighbors, then subtract 4 center and divide by h².
    LegacyPlane,
    /// Sum each axis' (left + right - 2 center), then divide by h².
    Cartesian,
    /// Successive per-axis subtractions of upwind Courant-weighted differences.
    Upwind,
}

pub(super) const fn periodic(
    left: &BoundaryCondition,
    right: &BoundaryCondition,
) -> Option<bool> {
    use BoundaryCondition::Dirichlet;
    use BoundaryCondition::DirichletProfile;
    use BoundaryCondition::Periodic;
    match (left, right) {
        | (Periodic, Periodic) => Some(true),
        | (Dirichlet(_) | DirichletProfile(_), Dirichlet(_) | DirichletProfile(_)) => Some(false),
        | _ => None,
    }
}

fn kernel(
    dims: &[usize],
    periodic: &[bool],
    stencil: Stencil,
) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(
        1,
        if matches!(stencil, Stencil::Upwind) {
            dims.len()
        } else {
            2
        },
    );
    let row = b.push(KernelOp::Row);
    let center = b.push(KernelOp::Input(0));
    let zero = b.idx(0);
    let mut active = b.num(1.0);
    let two = b.num(2.0);
    let twice = b.push(KernelOp::Mul(two, center));
    let mut sum = if matches!(stencil, Stencil::Upwind) {
        center
    } else {
        b.num(0.0)
    };
    let mut stride = 1;
    for (axis, (&size, &wrap)) in dims.iter().zip(periodic).enumerate() {
        let s = b.idx(stride as i64);
        let n = b.idx(size as i64);
        let last = b.idx((size - 1) as i64);
        let jump = b.idx(((size - 1) * stride) as i64);
        let line = b.push(KernelOp::IDiv(row, s));
        let position = b.push(KernelOp::IMod(line, n));
        let has_left = b.push(KernelOp::ICmp(Cmp::Gt, position, zero));
        let has_right = b.push(KernelOp::ICmp(Cmp::Lt, position, last));
        let previous = b.push(KernelOp::ISub(row, s));
        let next = b.push(KernelOp::IAdd(row, s));
        let (first, last) = if wrap {
            (
                b.push(KernelOp::ISub(row, jump)),
                b.push(KernelOp::IAdd(row, jump)),
            )
        } else {
            let interior = b.push(KernelOp::Mul(has_left, has_right));
            active = b.push(KernelOp::Mul(active, interior));
            (row, row)
        };
        let lo = b.push(KernelOp::Select(has_left, previous, last));
        let hi = b.push(KernelOp::Select(has_right, next, first));
        let left = b.push(KernelOp::Load(0, lo));
        let right = b.push(KernelOp::Load(0, hi));
        sum = match stencil {
            | Stencil::Upwind => {
                let courant = b.push(KernelOp::Param(axis as u32));
                let zero_value = b.num(0.0);
                let positive = b.push(KernelOp::Cmp(Cmp::Ge, courant, zero_value));
                let backward = b.push(KernelOp::Sub(center, left));
                let forward = b.push(KernelOp::Sub(right, center));
                let difference = b.push(KernelOp::Select(positive, backward, forward));
                let delta = b.push(KernelOp::Mul(courant, difference));
                b.push(KernelOp::Sub(sum, delta))
            },
            | Stencil::Line => {
                let diff = b.push(KernelOp::Sub(left, twice));
                b.push(KernelOp::Add(diff, right))
            },
            | Stencil::LegacyPlane => {
                let total = if stride == 1 {
                    right
                } else {
                    b.push(KernelOp::Add(sum, right))
                };
                b.push(KernelOp::Add(total, left))
            },
            | Stencil::Cartesian => {
                let pair = b.push(KernelOp::Add(left, right));
                let diff = b.push(KernelOp::Sub(pair, twice));
                b.push(KernelOp::Add(sum, diff))
            },
        };
        stride *= size;
    }
    if matches!(stencil, Stencil::LegacyPlane) {
        let four = b.num(4.0);
        let diagonal = b.push(KernelOp::Mul(four, center));
        sum = b.push(KernelOp::Sub(sum, diagonal));
    }
    let update = if matches!(stencil, Stencil::Upwind) {
        sum
    } else {
        let spacing_factor = b.push(KernelOp::Param(0));
        let lap = match stencil {
            | Stencil::Line => b.push(KernelOp::Mul(sum, spacing_factor)),
            | _ => b.push(KernelOp::Div(sum, spacing_factor)),
        };
        let scale = b.push(KernelOp::Param(1));
        let delta = b.push(KernelOp::Mul(scale, lap));
        b.push(KernelOp::Add(center, delta))
    };
    let value = b.push(KernelOp::Select(active, update, center));
    b.finish(vec![value])
}

#[derive(Clone, Copy)]
pub(super) struct ExplicitGrid<'a> {
    pub(super) dims: &'a [usize],
    pub(super) periodic: &'a [bool],
    pub(super) stencil: Stencil,
    pub(super) params: &'a [f64],
}

impl ExplicitGrid<'_> {
    /// All public output frames are requested. Only the return copy crosses
    /// back to the host; the next dispatch reads the existing device buffer.
    pub(super) fn history<T>(
        &self,
        initial: &[f64],
        steps: usize,
        frame: impl Fn(Vec<f64>) -> T,
    ) -> Option<Vec<T>> {
        if steps < 4 || initial.len() < 16_384 || !crate::backend::gpu_allowed() {
            return None;
        }
        let backend = crate::backend::current();
        let device = backend.compute_device()?;
        field::eligible(device, initial.len(), 1, steps).then_some(())?;
        self.run(device, initial, steps, frame)
    }

    // A representable field and Courant number alone do not imply that the
    // intermediate Laplacian fits a double-single device. For example, a
    // very large spacing can underflow the derivative before dt rescales it.
    fn in_range(
        &self,
        device: &dyn Device,
        values: &[f64],
    ) -> bool {
        if !field::representable(device, values) {
            return false;
        }
        if !device.info().emulated_f64 || matches!(self.stencil, Stencil::Upwind) {
            return true;
        }
        let multiplier = if matches!(self.stencil, Stencil::Line) {
            self.params[0]
        } else {
            self.params[0].recip()
        };
        let mut low = f64::INFINITY;
        let mut high = 0.0_f64;
        for &v in values {
            let x = v.abs();
            if x != 0.0 {
                low = low.min(x);
                high = high.max(x);
            }
        }
        if high == 0.0 {
            return true;
        }
        let low = low * multiplier;
        let high = high * multiplier;
        field::representable(
            device,
            &[low, high, low * self.params[1], high * self.params[1]],
        )
    }

    fn run<T>(
        &self,
        device: &dyn Device,
        initial: &[f64],
        steps: usize,
        frame: impl Fn(Vec<f64>) -> T,
    ) -> Option<Vec<T>> {
        // All tentative neighbor and wrap indices are signed 32-bit on a GPU.
        // The largest positive index expression is less than twice the size.
        if initial.len() > i32::MAX as usize / 2 || !self.in_range(device, initial) {
            return None;
        }
        if !field::representable(device, self.params)
            || (!matches!(self.stencil, Stencil::Upwind)
                && (self.params[0] <= 0.0 || self.params[1] < 0.0))
        {
            return None;
        }
        let ir = kernel(self.dims, self.periodic, self.stencil).ok()?;
        let mut state = ResidentFields::new(device, &ir, initial).ok()?;
        let mut history = Vec::new();
        history.try_reserve_exact(steps.checked_add(1)?).ok()?;
        history.push(frame(initial.to_vec()));
        // On double-single devices restore the exact boundary data in the
        // returned frames, including profiles and signed zeros.
        let fixed: Vec<usize> = if device.info().emulated_f64 && self.periodic.contains(&false) {
            (0..initial.len())
                .filter(|&i| {
                    let mut position = i;
                    self.dims.iter().zip(self.periodic).any(|(&n, &wrap)| {
                        let coordinate = position % n;
                        position /= n;
                        !wrap && (coordinate == 0 || coordinate == n - 1)
                    })
                })
                .collect()
        } else {
            Vec::new()
        };
        for _ in 0..steps {
            state.advance(&ir, self.params, 1).ok()?;
            let mut values = state.read().ok()?;
            if !self.in_range(device, &values) {
                return None;
            }
            for &i in &fixed {
                values[i] = initial[i];
            }
            history.push(frame(values));
        }
        Some(history)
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
    use crate::sim::fdm_nd::Boundary1D;
    use crate::sim::fdm_nd::Boundary3D;
    use crate::sim::fdm_nd::Field;
    use crate::sim::fdm_nd::Grid;
    use crate::sim::fdm_nd::Grid1D;
    use crate::sim::fdm_nd::Grid3D;
    use crate::sim::fdm_nd::HeatSpec;
    use crate::sim::fdm_nd::TimeStepping;
    use crate::sim::fdm_nd::{
        self,
    };

    fn samples(n: usize) -> Vec<f64> {
        (0..n).map(|i| (0.071 * i as f64).sin() + 1.1).collect()
    }

    #[test]
    fn resident_line_and_legacy_plane_preserve_every_snapshot() {
        let device = CpuDevice::sequential();
        let (h, dt) = (0.7_f64, 0.062);
        for nx in [3, 6, 19] {
            for wrap in [true, false] {
                let boundary = if wrap {
                    Boundary1D::periodic()
                } else {
                    Boundary1D {
                        left: BoundaryCondition::Dirichlet(0.53),
                        right: BoundaryCondition::DirichletProfile(vec![1.31]),
                    }
                };
                let grid = Grid1D { nx, h };
                let host = fdm_nd::solve_heat_1d(
                    grid,
                    0.9,
                    dt,
                    4,
                    &samples(nx),
                    &boundary,
                    TimeStepping::Explicit,
                )
                .unwrap();
                let shape = ExplicitGrid {
                    dims: &[nx],
                    periodic: &[wrap],
                    stencil: Stencil::Line,
                    params: &[(h * h).recip(), 0.9 * dt],
                };
                let output = shape
                    .run(&device, &host[0].values, 4, |values| values)
                    .unwrap();
                assert_eq!(output.len(), host.len());
                for (frame, expected) in output.iter().zip(host) {
                    assert_eq!(frame, &expected.values);
                }
            }
            let grid = Grid { nx, ny: 7, h };
            let original = samples(grid.len());
            let host = fdm_nd::solve_heat(&HeatSpec {
                grid,
                alpha: 0.9,
                steps: 5,
                dt,
                initial: original.clone(),
            })
            .unwrap();
            let shape = ExplicitGrid {
                dims: &[nx, 7],
                periodic: &[false; 2],
                stencil: Stencil::LegacyPlane,
                params: &[h * h, 0.9 * dt],
            };
            let output = shape
                .run(&device, &original, 5, |values| Field { grid, values })
                .unwrap();
            assert_eq!(output, host);
        }
    }

    fn check_volume(
        device: &dyn Device,
        tolerance: f64,
    ) {
        let grid = Grid3D {
            nx: 13,
            ny: 8,
            nz: 5,
            h: 0.5,
        };
        let mut bc = Boundary3D::periodic();
        bc.y_min = BoundaryCondition::DirichletProfile(samples(grid.nx * grid.nz));
        bc.y_max = BoundaryCondition::Dirichlet(-0.0);
        let host = fdm_nd::solve_heat_3d(
            grid,
            0.3,
            0.11,
            5,
            &samples(grid.len()),
            &bc,
            TimeStepping::Explicit,
        )
        .unwrap();
        let shape = ExplicitGrid {
            dims: &[grid.nx, grid.ny, grid.nz],
            periodic: &[true, false, true],
            stencil: Stencil::Cartesian,
            params: &[grid.h * grid.h, 0.3 * 0.11],
        };
        let out = shape
            .run(device, &host[0].values, 5, |values| values)
            .expect("resident device path");
        assert_eq!(out.len(), host.len());
        for (frame, expected) in out.iter().zip(host) {
            for (i, (&a, b)) in frame.iter().zip(expected.values).enumerate() {
                let y = i / grid.nx % grid.ny;
                if y == 0 || y == grid.ny - 1 {
                    assert_eq!(a.to_bits(), b.to_bits());
                } else {
                    assert!((a - b).abs() <= tolerance, "row {i}: {a} versus {b}");
                }
            }
        }
    }

    fn check_upwind(
        device: &dyn Device,
        tol: f64,
    ) {
        let grid = Grid3D {
            nx: 7,
            ny: 11,
            nz: 3,
            h: 0.8,
        };
        let bc = Boundary3D::periodic();
        let initial = samples(grid.len());
        for velocity in [[0.7, -0.4, 0.0], [-0.7, 0.0, 0.4]] {
            let dt = 0.31;
            let host = fdm_nd::solve_advection_3d(
                grid,
                (velocity[0], velocity[1], velocity[2]),
                dt,
                4,
                &initial,
                &bc,
            )
            .unwrap();
            let courant = velocity.map(|v| v * dt / grid.h);
            let shape = ExplicitGrid {
                dims: &[grid.nx, grid.ny, grid.nz],
                periodic: &[true; 3],
                stencil: Stencil::Upwind,
                params: &courant,
            };
            let frames = shape.run(device, &initial, 4, |v| v).unwrap();
            assert_eq!(frames.len(), host.len());
            for (frame, reference) in frames.iter().zip(host) {
                assert!(
                    frame
                        .iter()
                        .zip(&reference.values)
                        .all(|(x, y)| (x - y).abs() <= tol)
                );
            }
        }
    }

    #[test]
    fn mixed_periodic_and_profile_volume_matches_host() {
        check_volume(&CpuDevice::sequential(), 0.0);
        check_upwind(&CpuDevice::sequential(), 0.0);
    }

    #[cfg(feature = "gpu-wgpu")]
    #[test]
    fn gpu_adapter_runs_mixed_volume_with_exact_fixed_faces() {
        if let Some(device) = crate::backend::device::gpu::probe().first() {
            check_volume(&**device, 2e-11);
            check_upwind(&**device, 2e-11);
            if device.info().emulated_f64 {
                let tiny_derivative = ExplicitGrid {
                    dims: &[8],
                    periodic: &[true],
                    stencil: Stencil::Line,
                    params: &[1e-30, 1e29],
                };
                assert!(
                    tiny_derivative
                        .run(&**device, &[1e-15; 8], 1, |v| v)
                        .is_none()
                );
            }
            println!("gpu explicit grid test device: {}", device.info().name);
        } else {
            eprintln!("no wgpu adapter; skipping explicit grid test");
        }
    }
}

#[cfg(all(test, feature = "gpu-wgpu"))]
mod selected_tests;
