//! Conservative Lax–Friedrichs face fluxes on regular cell-centered grids.

use super::BurgersAxis;
use super::BurgersBoundary;
use crate::backend::device::Device;
use crate::backend::device::DeviceError;
use crate::backend::device::KernelBuilder;
use crate::backend::device::KernelIr;
use crate::backend::device::KernelOp;
use crate::backend::device::field;
use crate::backend::device::stencil::Edges;
use crate::backend::device::stencil::Stencil;
use crate::backend::tape::Reg;

fn physical(
    b: &mut KernelBuilder,
    value: Reg,
    half: Reg,
) -> Reg {
    let h = b.push(KernelOp::Mul(half, value));
    b.push(KernelOp::Mul(h, value))
}

fn kernel(axes: &[(usize, Edges)]) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(1, 2 * axes.len());
    let stencil = Stencil::new(&mut b, axes)?;
    let u = b.push(KernelOp::Input(0));
    let half = b.num(0.5);
    let flux_u = physical(&mut b, u, half);
    let mut value = u;
    for (axis, [left, right]) in stencil.neighbors.into_iter().enumerate() {
        let transport = b.push(KernelOp::Param(2 * axis as u32));
        let viscosity = b.push(KernelOp::Param(2 * axis as u32 + 1));
        let l = b.push(KernelOp::Load(0, left));
        let r = b.push(KernelOp::Load(0, right));
        let flux_l = physical(&mut b, l, half);
        let flux_r = physical(&mut b, r, half);
        let mut face = |l, r, fl, fr| {
            let jump = b.push(KernelOp::Sub(r, l));
            let diss = b.push(KernelOp::Mul(viscosity, jump));
            let sum = b.push(KernelOp::Add(fl, fr));
            let central = b.push(KernelOp::Mul(half, sum));
            b.push(KernelOp::Sub(central, diss))
        };
        let f_left = face(l, u, flux_l, flux_u);
        let f_right = face(u, r, flux_u, flux_r);
        let diff = b.push(KernelOp::Sub(f_right, f_left));
        let delta = b.push(KernelOp::Mul(transport, diff));
        value = b.push(KernelOp::Sub(value, delta));
    }
    b.finish(vec![value])
}

pub(super) fn advance(
    device: &dyn Device,
    initial: &[f64],
    axes: &[BurgersAxis],
    peak: f64,
    steps: usize,
) -> Option<Vec<f64>> {
    let mut geometry = Vec::new();
    let mut params = Vec::new();
    for a in axes.iter().filter(|a| a.extent > 1) {
        if peak * a.transport * axes.len() as f64 > 1.0 {
            return None;
        }
        let edge = match a.boundary {
            | BurgersBoundary::Outflow => Edges::Outflow,
            | BurgersBoundary::Periodic => Edges::Periodic,
        };
        geometry.push((a.extent, edge));
        params.extend([a.transport, a.viscosity]);
    }
    // In this monotone regime the range stays bounded by the input. Also
    // bound the squared flux, the viscosity times the jump, and their products
    // before using double-single's narrower exponent range.
    if geometry.is_empty()
        || !field::representable(device, initial)
        || !field::representable(device, &params)
        || (device.info().emulated_f64
            && (!(1e-12..=1e12).contains(&peak)
                || !params.iter().all(|x| (1e-12..=1e12).contains(x))))
    {
        return None;
    }
    let ir = kernel(&geometry).ok()?;
    let result = field::evolve_fields(device, &ir, initial, &params, steps).ok()?;
    result.iter().all(|v| v.is_finite()).then_some(result)
}

#[cfg(test)]
mod tests {
    use super::super::Mesh2D;
    use super::super::solve_advection_2d;
    use super::super::solve_burgers_nd_with_boundaries;
    use super::*;
    use crate::backend::device::CpuDevice;
    use crate::backend::device::DeviceBackend;
    use std::sync::Arc;

    #[test]
    fn unmarked_two_dimensional_advection_faces_use_zero_inflow() {
        let mut mesh = Mesh2D::new(3, 2, (3.0, 2.0), |_, _| 1.0);
        let result = solve_advection_2d(&mut mesh, (1.0, -2.0), 0.125, 1, |_, _, _, _| false);
        assert_eq!(result, [0.875, 1.0, 1.0, 0.625, 0.75, 0.75]);
        let mut line = Mesh2D::new(1, 1, (1.0, 1.0), |_, _| 2.0);
        assert_eq!(
            solve_advection_2d(&mut line, (-1.0, 2.0), 0.125, 1, |_, _, _, _| false),
            [1.25]
        );
    }

    fn compare(
        shape: &[usize],
        bc: &[BurgersBoundary],
        steps: usize,
        device: &dyn Device,
    ) {
        let dim = shape.len();
        let n: usize = shape.iter().product();
        let u: Vec<_> = (0..n)
            .map(|i| ((i as f64) * 0.037).sin() + 0.02 * ((i / shape[0]) as f64).cos())
            .collect();
        let mut stride = 1;
        let h: Vec<_> = (0..dim).map(|a| 1.2 + 0.4 * a as f64).collect();
        let axes: Vec<_> = shape
            .iter()
            .enumerate()
            .map(|(i, &extent)| {
                let a = BurgersAxis {
                    extent,
                    stride,
                    boundary: bc[i],
                    transport: 0.12 / h[i],
                    viscosity: 0.5 * (h[i] / (0.12 * dim as f64)),
                };
                stride *= extent;
                a
            })
            .collect();
        let cpu = Arc::new(DeviceBackend::new(Arc::new(CpuDevice::sequential())));
        let reference = crate::backend::with_backend(cpu, || {
            solve_burgers_nd_with_boundaries(&u, shape, &h, 0.12, steps, bc)
        })
        .unwrap();
        let got = advance(device, &u, &axes, 1.02, steps).unwrap();
        for (a, b) in got.iter().zip(&reference) {
            assert!((a - b).abs() < 1e-10);
        }
        if bc.iter().all(|v| *v == BurgersBoundary::Periodic) {
            assert!((u.iter().sum::<f64>() - got.iter().sum::<f64>()).abs() < 1e-8);
        }
    }

    #[test]
    fn device_fluxes_match_cpu_on_outflow_periodic_and_singleton_axes() {
        use BurgersBoundary::Outflow;
        use BurgersBoundary::Periodic;
        let cpu = CpuDevice::sequential();
        compare(&[15], &[Outflow], 5, &cpu);
        compare(&[9, 8], &[Periodic, Periodic], 4, &cpu);
        compare(&[8, 1, 7], &[Outflow, Periodic, Periodic], 3, &cpu);
    }

    #[test]
    #[cfg(feature = "gpu-wgpu")]
    fn wgpu_burgers_realizes_cell_centered_mixed_faces() {
        use BurgersBoundary::Outflow;
        use BurgersBoundary::Periodic;
        let Some(dev) = crate::backend::device::gpu::probe().into_iter().next() else {
            return;
        };
        compare(&[35, 27, 19], &[Periodic, Outflow, Periodic], 7, &*dev);
        println!("gpu finite-volume Burgers test device: {}", dev.info().name);
        let bc = [Periodic, Outflow];
        let init: Vec<_> = (0..131 * 127)
            .map(|i| (f64::from(i) * 0.01).sin())
            .collect();
        let run = || {
            solve_burgers_nd_with_boundaries(&init, &[131, 127], &[1.0, 1.4], 0.1, 8, &bc).unwrap()
        };
        let cpu = crate::backend::with_backend(
            Arc::new(DeviceBackend::new(Arc::new(CpuDevice::sequential()))),
            run,
        );
        let gpu = crate::backend::with_backend(Arc::new(DeviceBackend::new(dev)), run);
        assert!(gpu.iter().zip(cpu).all(|(a, b)| (a - b).abs() < 1e-10));
    }
}
