//! Resident magnetic and electric updates for the damped transverse model.

use super::DAMPING_FACTOR;
use super::DAMPING_WIDTH;
use super::FdtdParameters;
use super::pulse;
use crate::backend::device::DeviceError;
use crate::backend::device::KernelBuilder;
use crate::backend::device::KernelIr;
use crate::backend::device::KernelOp;
use crate::backend::device::field::ResidentFields;
use crate::backend::device::field::{
    self,
};
use crate::backend::tape::Cmp;
use crate::backend::tape::Reg;

struct Cell {
    row: Reg,
    x: Reg,
    y: Reg,
    stride: Reg,
    last_x: Reg,
    last_y: Reg,
}

impl Cell {
    fn new(
        b: &mut KernelBuilder,
        params: &FdtdParameters,
    ) -> Self {
        let row = b.push(KernelOp::Row);
        let stride = b.idx(params.height as i64);
        Self {
            row,
            x: b.push(KernelOp::IDiv(row, stride)),
            y: b.push(KernelOp::IMod(row, stride)),
            stride,
            last_x: b.idx(params.width as i64 - 1),
            last_y: b.idx(params.height as i64 - 1),
        }
    }

    fn before_end(
        &self,
        b: &mut KernelBuilder,
    ) -> Reg {
        let x = b.push(KernelOp::ICmp(Cmp::Lt, self.x, self.last_x));
        let y = b.push(KernelOp::ICmp(Cmp::Lt, self.y, self.last_y));
        b.push(KernelOp::Mul(x, y))
    }
}

fn magnetic(params: &FdtdParameters) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(3, 0);
    let cell = Cell::new(&mut b, params);
    let valid = cell.before_end(&mut b);
    let one = b.idx(1);
    let half = b.num(0.5);
    let ez = b.push(KernelOp::Input(0));
    let hx = b.push(KernelOp::Input(1));
    let hy = b.push(KernelOp::Input(2));
    let mut outputs = vec![ez];
    for (offset, old, direction) in [(one, hx, -1), (cell.stride, hy, 1)] {
        let p = b.push(KernelOp::IAdd(cell.row, offset));
        let p = b.push(KernelOp::Select(valid, p, cell.row));
        let forward = b.push(KernelOp::Load(0, p));
        let diff = b.push(KernelOp::Sub(forward, ez));
        let delta = b.push(KernelOp::Mul(half, diff));
        let next = if direction < 0 {
            b.push(KernelOp::Sub(old, delta))
        } else {
            b.push(KernelOp::Add(old, delta))
        };
        outputs.push(b.push(KernelOp::Select(valid, next, old)));
    }
    b.finish(outputs)
}

fn electric(params: &FdtdParameters) -> Result<KernelIr, DeviceError> {
    let mut b = KernelBuilder::new(3, 1);
    let cell = Cell::new(&mut b, params);
    let half = b.num(0.5);
    let zero = b.idx(0);
    let one = b.idx(1);
    let ez = b.push(KernelOp::Input(0));
    let hx = b.push(KernelOp::Input(1));
    let hy = b.push(KernelOp::Input(2));
    let valid = cell.before_end(&mut b);
    let above_min_x = b.push(KernelOp::ICmp(Cmp::Gt, cell.x, zero));
    let above_min_y = b.push(KernelOp::ICmp(Cmp::Gt, cell.y, zero));
    let above_min = b.push(KernelOp::Mul(above_min_x, above_min_y));
    let interior = b.push(KernelOp::Mul(valid, above_min));
    let left = b.push(KernelOp::ISub(cell.row, one));
    let up = b.push(KernelOp::ISub(cell.row, cell.stride));
    let left = b.push(KernelOp::Select(interior, left, cell.row));
    let up = b.push(KernelOp::Select(interior, up, cell.row));
    let hx_left = b.push(KernelOp::Load(1, left));
    let hy_up = b.push(KernelOp::Load(2, up));
    let dy = b.push(KernelOp::Sub(hx, hx_left));
    let dx = b.push(KernelOp::Sub(hy, hy_up));
    let curl = b.push(KernelOp::Sub(dx, dy));
    let delta = b.push(KernelOp::Mul(half, curl));
    let advanced = b.push(KernelOp::Add(ez, delta));
    let value = b.push(KernelOp::Select(interior, advanced, ez));
    let source = b.idx((params.source_pos.0 * params.height + params.source_pos.1) as i64);
    let point = b.push(KernelOp::ICmp(Cmp::Eq, cell.row, source));
    let pulse = b.push(KernelOp::Param(0));
    let excited = b.push(KernelOp::Add(value, pulse));
    let value = b.push(KernelOp::Select(point, excited, value));

    let near = b.idx(DAMPING_WIDTH as i64);
    let far_x = b.idx(params.width.saturating_sub(DAMPING_WIDTH) as i64);
    let far_y = b.idx(params.height.saturating_sub(DAMPING_WIDTH) as i64);
    let x0 = b.push(KernelOp::ICmp(Cmp::Ge, cell.x, near));
    let x1 = b.push(KernelOp::ICmp(Cmp::Lt, cell.x, far_x));
    let y0 = b.push(KernelOp::ICmp(Cmp::Ge, cell.y, near));
    let y1 = b.push(KernelOp::ICmp(Cmp::Lt, cell.y, far_y));
    let inside_x = b.push(KernelOp::Mul(x0, x1));
    let inside_y = b.push(KernelOp::Mul(y0, y1));
    let undamped = b.push(KernelOp::Mul(inside_x, inside_y));
    let damping = b.num(DAMPING_FACTOR);
    let damped = b.push(KernelOp::Mul(value, damping));
    let value = b.push(KernelOp::Select(undamped, value, damped));
    b.finish(vec![value, hx, hy])
}

pub(super) fn run(
    params: &FdtdParameters,
    cells: usize,
    record: bool,
) -> Option<(Vec<Vec<f64>>, Vec<f64>)> {
    let backend = crate::backend::current();
    let device = backend.compute_device()?;
    if params.width < 3
        || params.height < 3
        || !params.source_freq.is_finite()
        || !field::eligible(device, cells, 3, params.time_steps)
    {
        return None;
    }
    let h = magnetic(params).ok()?;
    let e = electric(params).ok()?;
    let mut storage = vec![0.0; cells * 3];
    let mut fields = ResidentFields::new(device, &h, &storage).ok()?;
    let excitation = pulse(params.source_freq);
    let mut frames = Vec::new();
    for step in 0..params.time_steps {
        fields
            .advance_stages(&[(&h, &[]), (&e, &[excitation(step)])], 1)
            .ok()?;
        if record && step.is_multiple_of(5) {
            fields.read_into(&mut storage).ok()?;
            if !storage[..cells].iter().all(|x| x.is_finite()) {
                return None;
            }
            frames.push(storage[..cells].to_vec());
        }
    }
    if record {
        device.synchronize().ok()?;
        return Some((frames, Vec::new()));
    }
    fields.read_into(&mut storage).ok()?;
    storage.truncate(cells);
    storage
        .iter()
        .all(|x| x.is_finite())
        .then_some((frames, storage))
}

#[cfg(all(test, feature = "gpu-wgpu"))]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "test setup requires a valid fixture"
)]
mod tests {
    use super::*;
    use crate::backend::device::DeviceBackend;
    use crate::backend::{
        self,
    };
    use std::sync::Arc;

    #[test]
    fn gpu_transverse_fdtd_preserves_source_damping_and_snapshot_cadence() {
        let devices = backend::device::gpu::probe();
        let Some(device) = devices.first() else {
            eprintln!("no wgpu adapter; skipping transverse FDTD test");
            return;
        };
        let parameters = FdtdParameters {
            width: 151,
            height: 113,
            time_steps: 16,
            source_pos: (3, 57),
            source_freq: 0.11,
        };
        let cells = parameters.width * parameters.height;
        let mut snapshots = Vec::new();
        let reference = super::super::propagate_fdtd(&parameters, cells, |step, ez| {
            if step.is_multiple_of(5) {
                snapshots.push(ez.to_vec());
            }
        });
        let backend = Arc::new(DeviceBackend::new(device.clone()));
        let (frames, _) =
            backend::with_backend(backend.clone(), || run(&parameters, cells, true)).unwrap();
        let (_, final_field) =
            backend::with_backend(backend, || run(&parameters, cells, false)).unwrap();
        assert_eq!(frames.len(), 4);
        for (actual, expected) in frames
            .iter()
            .zip(&snapshots)
            .chain([(&final_field, &reference)])
        {
            assert!(
                actual
                    .iter()
                    .zip(expected)
                    .all(|(x, y)| (x - y).abs() < 5e-12)
            );
        }
        println!("gpu transverse FDTD test device: {}", device.info().name);
    }
}
