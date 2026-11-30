//! Fixed-size, column-major simulation state with device-resident steps.

use std::sync::Arc;

use super::Buffer;
use super::CompiledKernel;
use super::Device;
use super::DeviceError;
use super::DeviceKind;
use super::Dtype;
use super::KernelIr;

/// A size and capability check shared by explicitly accelerated grid solvers.
pub fn eligible(
    device: &dyn Device,
    rows: usize,
    columns: usize,
    steps: usize,
) -> bool {
    crate::backend::gpu_allowed()
        && rows >= 16_384
        && steps >= 4
        && matches!(device.info().kind, DeviceKind::Gpu(_))
        && device.info().ops.structured
        && device.info().dtypes.contains(&Dtype::F64)
        && rows.checked_mul(columns).is_some_and(|size| {
            size <= device.info().max_buffer_elems && i32::try_from(size).is_ok()
        })
}

/// Whether finite inputs fit the device's `F64` encoding with arithmetic headroom.
pub fn representable(
    device: &dyn Device,
    values: &[f64],
) -> bool {
    if device.info().emulated_f64 {
        values
            .iter()
            .all(|&x| x == 0.0 || (1e-30..=1e30).contains(&x.abs()))
    } else {
        values.iter().all(|x| x.is_finite())
    }
}

fn columns_for(
    ir: &KernelIr,
    len: usize,
) -> Result<usize, DeviceError> {
    let columns = ir.inputs;
    if columns == 0 || columns != ir.outputs.len() || !len.is_multiple_of(columns) {
        return Err(DeviceError::Mismatch(
            "resident fields require the same nonzero number of input and output columns".into(),
        ));
    }
    Ok(columns)
}

/// Two alternating device buffers. Each field column has the same number of rows.
pub struct ResidentFields<'a> {
    device: &'a dyn Device,
    columns: usize,
    rows: usize,
    current: Buffer,
    next: Buffer,
    layout_kernel: Arc<dyn CompiledKernel>,
}

impl<'a> ResidentFields<'a> {
    /// Uploads the concatenated initial field columns and allocates the next buffer.
    ///
    /// # Errors
    /// Rejects an incompatible field layout and propagates buffer errors.
    pub fn new(
        device: &'a dyn Device,
        layout_ir: &KernelIr,
        initial: &[f64],
    ) -> Result<Self, DeviceError> {
        let columns = columns_for(layout_ir, initial.len())?;
        let layout_kernel = device.compile(layout_ir)?;
        Ok(Self {
            device,
            columns,
            rows: initial.len() / columns,
            current: device.upload(initial, Dtype::F64)?,
            next: device.alloc(initial.len(), Dtype::F64)?,
            layout_kernel,
        })
    }

    /// Advances with a fixed kernel and parameters for `steps` iterations.
    ///
    /// # Errors
    /// Rejects a change of layout and propagates compilation or dispatch errors.
    /// Discard the fields after a dispatch error and retry from the host input.
    pub fn advance(
        &mut self,
        ir: &KernelIr,
        params: &[f64],
        steps: usize,
    ) -> Result<(), DeviceError> {
        self.check_layout(ir, params)?;
        if steps == 0 || self.rows == 0 {
            return Ok(());
        }
        let kernel = self.kernel(ir)?;
        self.device.launch_repeated(
            &*kernel,
            self.rows,
            [&mut self.current, &mut self.next],
            params,
            steps,
        )?;
        if !steps.is_multiple_of(2) {
            std::mem::swap(&mut self.current, &mut self.next);
        }
        Ok(())
    }

    /// Repeats an ordered sequence of stages with the same field layout.
    /// Each stage reads the state produced by the immediately preceding stage.
    ///
    /// # Errors
    /// Both the layout and all stages must be valid. Discard the fields if
    /// dispatch fails and restart on the host with the original input.
    pub fn advance_stages(
        &mut self,
        stages: &[(&KernelIr, &[f64])],
        steps: usize,
    ) -> Result<(), DeviceError> {
        if let [(ir, params)] = stages {
            return self.advance(ir, params, steps);
        }
        for (ir, params) in stages {
            self.check_layout(ir, params)?;
        }
        if steps == 0 || self.rows == 0 {
            return Ok(());
        }
        let kernels = stages
            .iter()
            .map(|&(ir, params)| self.kernel(ir).map(|kernel| (kernel, params)))
            .collect::<Result<Vec<_>, _>>()?;
        for _ in 0..steps {
            for (kernel, params) in &kernels {
                self.device
                    .launch(&**kernel, self.rows, &self.current, params, &mut self.next)?;
                std::mem::swap(&mut self.current, &mut self.next);
            }
        }
        Ok(())
    }

    fn kernel(
        &self,
        ir: &KernelIr,
    ) -> Result<Arc<dyn CompiledKernel>, DeviceError> {
        if self.layout_kernel.ir().same_program(ir) {
            Ok(Arc::clone(&self.layout_kernel))
        } else {
            self.device.compile(ir)
        }
    }

    fn check_layout(
        &self,
        ir: &KernelIr,
        params: &[f64],
    ) -> Result<(), DeviceError> {
        if ir.inputs != self.columns
            || ir.outputs.len() != self.columns
            || ir.params != params.len()
        {
            return Err(DeviceError::Mismatch(
                "resident field layout or parameter count mismatch".into(),
            ));
        }
        Ok(())
    }

    /// Downloads the current fields without interrupting their residency.
    ///
    /// # Errors
    /// Propagates execution or readback errors from the device.
    pub fn read(&self) -> Result<Vec<f64>, DeviceError> {
        let mut result = vec![0.0; self.current.len()];
        self.read_into(&mut result)?;
        Ok(result)
    }

    /// Downloads the current fields into reusable host storage.
    ///
    /// # Errors
    /// Propagates device errors, including an output length mismatch.
    pub fn read_into(
        &self,
        output: &mut [f64],
    ) -> Result<(), DeviceError> {
        self.device.download(&self.current, output)
    }
}

/// Advances a fixed-size collection of fields with one upload and one readback.
///
/// # Errors
/// Rejects mismatched fields and parameters, or returns a device error. The
/// caller's initial conditions remain available for a CPU retry.
pub fn evolve_fields(
    device: &dyn Device,
    ir: &KernelIr,
    initial: &[f64],
    params: &[f64],
    steps: usize,
) -> Result<Vec<f64>, DeviceError> {
    columns_for(ir, initial.len())?;
    if ir.params != params.len() {
        return Err(DeviceError::Mismatch(
            "resident field parameter count mismatch".into(),
        ));
    }
    if steps == 0 || initial.is_empty() {
        return Ok(initial.to_vec());
    }
    let mut fields = ResidentFields::new(device, ir, initial)?;
    fields.advance(ir, params, steps)?;
    fields.read()
}

#[cfg(all(test, feature = "gpu-wgpu"))]
#[allow(
    clippy::unwrap_used,
    clippy::expect_used,
    reason = "test setup requires a valid fixture"
)]
mod tests {
    use super::*;
    use crate::backend::device::KernelBuilder;
    use crate::backend::device::KernelOp;

    #[test]
    fn gpu_repeated_fields_preserve_phase_and_buffer_order() {
        let devices = crate::backend::device::gpu::probe();
        let Some(device) = devices.first() else {
            eprintln!("no wgpu adapter; skipping resident field test");
            return;
        };
        let mut builder = KernelBuilder::new(2, 1);
        let x = builder.push(KernelOp::Input(0));
        let y = builder.push(KernelOp::Input(1));
        let increment = builder.push(KernelOp::Param(0));
        let next_x = builder.push(KernelOp::Add(y, increment));
        let ir = builder.finish(vec![next_x, x]).unwrap();
        let initial = [1.0, 3.0, 2.0, 4.0];
        let mut fields = ResidentFields::new(&**device, &ir, &initial).unwrap();
        fields.advance(&ir, &[2.0], 257).unwrap();
        assert_eq!(fields.read().unwrap(), [260.0, 262.0, 257.0, 259.0]);
        fields
            .advance_stages(&[(&ir, &[1.0]), (&ir, &[5.0])], 2)
            .unwrap();
        assert_eq!(fields.read().unwrap(), [270.0, 272.0, 259.0, 261.0]);
        println!("gpu resident field test device: {}", device.info().name);
    }
}
