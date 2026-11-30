//! Periodic, lossless vacuum Yee steps. Each stage reads only the opposite field.

use super::Yee;
use crate::backend::device::Device;
use crate::backend::device::DeviceError;
use crate::backend::device::KernelBuilder;
use crate::backend::device::KernelIr;
use crate::backend::device::KernelOp;
use crate::backend::device::field;
use crate::backend::tape::Cmp;
use crate::backend::tape::Reg;

pub(super) fn supports(s: &Yee) -> bool {
    let dim = s.cfg.dim;
    let Some(mesh) = s.cfg.h.get(..dim) else {
        return false;
    };
    dim > 0
        && s.periodic[..dim].iter().all(|&p| p)
        && s.cfg.n[dim..].iter().all(|&n| n == 1)
        && mesh.iter().all(|&h| h.is_finite() && h > 0.0)
        && s.dt.is_finite()
        && s.dt > 0.0
        && mesh.iter().map(|h| (s.dt / h).powi(2)).sum::<f64>() <= 1.0 + 4.0 * f64::EPSILON
        && s.cfg.eps_r.is_none()
        && s.sigma.is_empty()
        && s.layers.is_empty()
        && s.dm.is_none()
        && !s.use_pml
        && s.sources.is_empty()
        && s.pw.is_none()
        && s.obl.is_none()
}

/// Compute a periodic neighbor once per active axis and reuse it in both curl terms.
fn stage(
    shape: [usize; 3],
    magnetic: bool,
) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(6, 4);
    let row = b.push(KernelOp::Row);
    let zero = b.idx(0);
    let dt = b.push(KernelOp::Param(3));
    let center: [Reg; 6] = std::array::from_fn(|j| b.push(KernelOp::Input(j as u32)));
    let mut neighbors = [row; 3];
    let mut stride = 1;
    for (axis, &extent) in shape.iter().enumerate() {
        if extent > 1 {
            let size = b.idx(extent as i64);
            let step = b.idx(stride as i64);
            let distance = b.idx(((extent - 1) * stride) as i64);
            let quotient = b.push(KernelOp::IDiv(row, step));
            let coord = b.push(KernelOp::IMod(quotient, size));
            let (edge, near, wrapped) = if magnetic {
                let last = b.idx(extent as i64 - 1);
                (
                    last,
                    b.push(KernelOp::IAdd(row, step)),
                    b.push(KernelOp::ISub(row, distance)),
                )
            } else {
                (
                    zero,
                    b.push(KernelOp::ISub(row, step)),
                    b.push(KernelOp::IAdd(row, distance)),
                )
            };
            let boundary = b.push(KernelOp::ICmp(Cmp::Eq, coord, edge));
            neighbors[axis] = b.push(KernelOp::Select(boundary, wrapped, near));
        }
        stride *= extent;
    }
    let mut out = center;
    let (src, dst) = if magnetic { (0, 3) } else { (3, 0) };
    for component in 0..3 {
        let a = (component + 1) % 3;
        let c = (component + 2) % 3;
        let mut gradient = |axis: usize, col: usize| {
            if shape[axis] == 1 {
                return b.num(0.0);
            }
            let near = b.push(KernelOp::Load(col as u32, neighbors[axis]));
            let here = center[col];
            let diff = if magnetic {
                KernelOp::Sub(near, here)
            } else {
                KernelOp::Sub(here, near)
            };
            let diff = b.push(diff);
            let spacing = b.push(KernelOp::Param(axis as u32));
            b.push(KernelOp::Div(diff, spacing))
        };
        let first = gradient(a, src + c);
        let second = gradient(c, src + a);
        let curl = b.push(KernelOp::Sub(first, second));
        let delta = b.push(KernelOp::Mul(dt, curl));
        let col = dst + component;
        out[col] = b.push(if magnetic {
            KernelOp::Sub(center[col], delta)
        } else {
            KernelOp::Add(center[col], delta)
        });
    }
    b.finish(out.to_vec())
}

pub(super) fn advance(
    s: &mut Yee,
    device: &dyn Device,
    steps: usize,
) -> Option<()> {
    let n = s.cfg.n.iter().try_fold(1usize, |v, &e| v.checked_mul(e))?;
    if n == 0
        || !s
            .f
            .iter()
            .all(|f| f.len() == n && field::representable(device, f))
    {
        return None;
    }
    let [hx, hy, hz] = s.cfg.h;
    let params = [hx, hy, hz, s.dt];
    if !field::representable(device, &params) {
        return None;
    }
    let magnetic = stage(s.cfg.n, true).ok()?;
    let electric = stage(s.cfg.n, false).ok()?;
    let initial: Vec<_> = s.f.iter().flatten().copied().collect();
    let mut fields = field::ResidentFields::new(device, &magnetic, &initial).ok()?;
    fields
        .advance_stages(&[(&magnetic, &params), (&electric, &params)], steps)
        .ok()?;
    let result = fields.read().ok()?;
    if !result.iter().all(|v| v.is_finite()) {
        return None;
    }
    // Commit only after the complete trajectory has returned. CPU recovery can
    // restart from exactly the caller's E, H and clock after any device error.
    for (f, values) in s.f.iter_mut().zip(result.chunks_exact(n)) {
        f.copy_from_slice(values);
    }
    for _ in 0..steps {
        s.t += s.dt;
    }
    Some(())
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
    use crate::sim::boundary::BoundaryCondition;
    use crate::sim::boundary::FaceBcs;
    use crate::sim::yee_fdtd::YeeConfig;

    fn setup(n: &[usize]) -> Yee {
        let mut config = YeeConfig::new(n, &[0.6, 1.1, 1.7][..n.len()]).unwrap();
        config.bcs = FaceBcs::uniform(&BoundaryCondition::Periodic);
        let mut s = Yee::new(config).unwrap();
        for (c, f) in s.f.iter_mut().enumerate() {
            for (i, v) in f.iter_mut().enumerate() {
                *v = ((c + 2) as f64 * (i as f64 * 0.027 + 0.8)).sin();
            }
        }
        s
    }

    fn compare(
        n: &[usize],
        steps: usize,
        device: &dyn Device,
        tol: f64,
    ) {
        let mut cpu = setup(n);
        let mut gpu = setup(n);
        assert!(supports(&gpu));
        for _ in 0..steps {
            cpu.step();
        }
        advance(&mut gpu, device, steps).unwrap();
        assert_eq!(gpu.t, cpu.t);
        for (f, g) in cpu.f.iter().zip(&gpu.f) {
            for (x, y) in f.iter().zip(g) {
                assert!((x - y).abs() <= tol, "{x} versus {y}");
            }
        }
    }

    #[test]
    fn staged_periodic_curls_match_staggered_steps_in_every_dimension() {
        let device = CpuDevice::sequential();
        for n in [&[17][..], &[11, 9], &[9, 6, 7]] {
            for steps in [1, 2, 5] {
                compare(n, steps, &device, 0.0);
            }
        }
        let mut s = setup(&[11, 7]);
        s.periodic[1] = false;
        assert!(!supports(&s));
        s.periodic[1] = true;
        s.dt *= 1.5;
        assert!(!supports(&s));
    }

    #[cfg(feature = "gpu-wgpu")]
    #[test]
    fn wgpu_periodic_yee_matches_all_six_fields_and_clock() {
        let Some(device) = crate::backend::device::gpu::probe().into_iter().next() else {
            eprintln!("no wgpu adapter; skipping periodic Yee test");
            return;
        };
        compare(&[129, 129], 5, &*device, 1e-8);
        compare(&[35, 26, 19], 4, &*device, 1e-8);
        let mut expected = setup(&[129, 129]);
        for _ in 0..5 {
            expected.step();
        }
        let mut actual = setup(&[129, 129]);
        let selected =
            std::sync::Arc::new(crate::backend::device::DeviceBackend::new(device.clone()));
        crate::backend::with_backend(selected, || actual.run(5));
        assert_eq!(expected.t, actual.t);
        assert!(
            expected
                .f
                .iter()
                .flatten()
                .zip(actual.f.iter().flatten())
                .all(|(a, b)| (a - b).abs() < 1e-8)
        );
        println!("gpu periodic Yee test device: {}", device.info().name);
    }
}
