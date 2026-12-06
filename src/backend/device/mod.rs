//! # Devices: data-parallel execution
//!
//! [`Backend`] compiles one closed-form term to a *scalar*
//! function. A [`Device`] is the other axis: it runs one program over *many
//! rows* (the rows of a data set, the cells of a grid, the initial conditions
//! of an ensemble), on whatever hardware it represents. The two compose:
//! [`DeviceBackend`] is a `Backend` whose compiled functions evaluate batches
//! on a device.
//!
//! The layers, from the user down:
//!
//! 1. [`DeviceRegistry`] / [`registry`]: discovery. Lists [`DeviceInfo`]
//!    (kind, capabilities, precision) without touching device memory.
//! 2. [`Device`]: allocate, [`upload`](Device::upload) /
//!    [`download`](Device::download) ([`Buffer`] transfers are explicit and
//!    never implicit), [`compile`](Device::compile) a [`KernelIr`],
//!    [`launch`](Device::launch) it over `rows`, [`reduce`](Device::reduce),
//!    [`matmul`](Device::matmul).
//! 3. [`KernelIr`]: the backend-neutral program, lowered from a
//!    [`Tape`](super::tape::Tape). Everything a device compiles, whether Rust
//!    loops, WGSL ([`wgsl`]) or a future PTX/SPIR-V/MSL emitter, starts here.
//! 4. [`ensemble_rk4`]: "the same program over many initial conditions",
//!    expressed through the same launch operations as grid steps.
//!
//! ## Data layout
//!
//! Kernel inputs and outputs are **column-major (structure of arrays)** in one
//! flat buffer: `input[i * rows + row]`, `output[k * rows + row]`. This is
//! what a GPU wants (coalesced loads), what a CPU auto-vectoriser wants, and
//! what lets one storage binding carry any number of columns. Parameters
//! (`Param`) are a small host slice delivered with every launch (a uniform).
//!
//! ## Built-in devices
//!
//! | id | kind | notes |
//! |---|---|---|
//! | `cpu` | [`DeviceKind::Cpu`] | single thread, lane blocks the compiler vectorises; always available; the reference |
//! | `cpu-parallel` | [`DeviceKind::CpuParallel`] | same loops, rows split over the rayon pool; bit-identical to `cpu` |
//! | `gpu:wgpu:N` | [`DeviceKind::Gpu`] | feature `gpu-wgpu`; WGSL with `F32` and double-single `F64` |
//!
//! New devices: [`DeviceRegistry::register`]; see `docs/BACKENDS.md`.
//!
//! ## Unsafe code
//!
//! None in this module. The only `unsafe` a GPU device would need is buffer
//! byte-casting, which the `gpu-wgpu` implementation delegates to `bytemuck`.

#![allow(
    clippy::indexing_slicing,
    clippy::arithmetic_side_effects,
    clippy::cast_possible_truncation,
    clippy::cast_precision_loss,
    clippy::missing_docs_in_private_items,
    clippy::module_name_repetitions,
    clippy::single_call_fn,
    clippy::too_many_arguments,
    clippy::needless_range_loop,
    reason = "numerical kernels index column-major buffers whose extents are \
              validated once per launch (see `check_launch`)"
)]

use std::any::Any;
use std::fmt;
use std::sync::Arc;
use std::sync::OnceLock;
use std::sync::RwLock;
use std::sync::atomic::AtomicU64;
use std::sync::atomic::Ordering;

use serde::Deserialize;
use serde::Serialize;

pub mod array;
pub mod cpu;
pub mod ds;
pub mod emit;
pub(crate) mod field;
#[cfg(feature = "gpu-wgpu")]
pub mod gpu;
pub mod kernel;
#[cfg(feature = "jit")]
pub mod native;
pub mod plan;
pub(crate) mod stencil;
pub mod wgsl;

#[cfg(test)]
mod tests;

pub use cpu::CpuDevice;
pub use kernel::Fold;
pub use kernel::KernelBuilder;
pub use kernel::KernelIr;
pub use kernel::KernelOp;
pub use kernel::rk4_step;

use super::Backend;
use super::BackendError;
use super::Compiled;
use super::CompiledMulti;
use super::TapeFunction;
use super::tape;
use crate::graph::Graph;
use crate::graph::NodeId;
use crate::graph::SymbolId;

/// Why a device operation failed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum DeviceError {
    /// The device cannot do this (an operation, a data type, a host call).
    Unsupported(String),
    /// The arguments do not fit: wrong sizes, a buffer of another device or
    /// another data type.
    Mismatch(String),
    /// The kernel is malformed.
    InvalidKernel(String),
    /// A buffer could not be allocated.
    OutOfMemory(String),
    /// The underlying API reported an error.
    Backend(String),
}

impl fmt::Display for DeviceError {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        let (what, why) = match self {
            | Self::Unsupported(w) => ("unsupported on this device", w),
            | Self::Mismatch(w) => ("argument mismatch", w),
            | Self::InvalidKernel(w) => ("invalid kernel", w),
            | Self::OutOfMemory(w) => ("out of device memory", w),
            | Self::Backend(w) => ("device backend error", w),
        };
        write!(f, "{what}: {why}")
    }
}

impl std::error::Error for DeviceError {}

impl From<DeviceError> for BackendError {
    fn from(e: DeviceError) -> Self {
        Self::Codegen(e.to_string())
    }
}

/// Element type of a [`Buffer`] on the device. Host transfers always use
/// `f64`; the device converts.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Dtype {
    /// 32-bit float (what WGSL and most GPUs compute in).
    F32,
    /// 64-bit float (IEEE double; the semantics of the tape).
    F64,
}

/// Graphics/compute API of a GPU device.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum GpuApi {
    /// Through the `wgpu` crate (Vulkan, Metal, DX12 or GL underneath).
    Wgpu,
    /// NVIDIA CUDA.
    Cuda,
    /// Apple Metal.
    Metal,
    /// Vulkan directly.
    Vulkan,
    /// `OpenCL`.
    OpenCl,
}

/// What a device is.
#[derive(Clone, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum DeviceKind {
    /// One host thread.
    Cpu,
    /// The host's thread pool (rayon) over auto-vectorised loops.
    CpuParallel,
    /// A GPU through the given API.
    Gpu(GpuApi),
    /// Anything else (FPGA, remote worker, test double); the string names it.
    Custom(String),
}

impl DeviceKind {
    /// A short stable tag: `cpu`, `cpu-parallel`, `gpu-wgpu`, `gpu-cuda`...
    #[must_use]
    pub fn tag(&self) -> String {
        match self {
            | Self::Cpu => "cpu".into(),
            | Self::CpuParallel => "cpu-parallel".into(),
            | Self::Gpu(api) => {
                format!("gpu-{}", format!("{api:?}").to_ascii_lowercase())
            },
            | Self::Custom(name) => format!("custom-{name}"),
        }
    }
}

/// The operations a device implements. A launch of an unsupported one
/// returns [`DeviceError::Unsupported`]; nothing is emulated silently.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[allow(
    clippy::struct_excessive_bools,
    reason = "intentional lint suppression"
)] // independent capability flags of a serialized public type
pub struct DeviceOps {
    /// [`Device::launch`] of elementwise kernels.
    pub elementwise: bool,
    /// [`Device::reduce`].
    pub reduce: bool,
    /// [`Device::matmul`].
    pub matmul: bool,
    /// [`Device::launch_cols`] of structured kernels: index arithmetic,
    /// addressed loads, columns of independent lengths and a fold. A device
    /// with this flag runs everything in [`array`](mod@array).
    #[serde(default)]
    pub structured: bool,
}

/// Description of a device, fixed for its lifetime.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct DeviceInfo {
    /// Registry id (`cpu`, `cpu-parallel`, `gpu:wgpu:0`); unique.
    pub id: String,
    /// Human name (adapter name for a GPU).
    pub name: String,
    /// What it is.
    pub kind: DeviceKind,
    /// Data types its buffers and kernels support.
    pub dtypes: Vec<Dtype>,
    /// Operations it implements.
    pub ops: DeviceOps,
    /// Informational parallelism at construction: CPU workers or the enabled
    /// GPU device's maximum workgroup invocations.
    pub parallelism: usize,
    /// Size limit for a kernel buffer, in elements of the widest supported
    /// type. Available memory and launch shape can impose smaller limits.
    pub max_buffer_elems: usize,
    /// Device memory is host memory (transfers are copies within RAM).
    pub unified_memory: bool,
    /// Results do not depend on thread count or scheduling.
    pub deterministic: bool,
    /// [`Dtype::F64`] is emulated by pairs of `f32` ([`ds`]): about 48
    /// significant bits and the exponent range of `f32`, not IEEE double.
    #[serde(default)]
    pub emulated_f64: bool,
}

/// Device-private buffer contents.
pub trait Storage: Any + Send + Sync {
    /// Upcast for the owning device to recover its concrete type.
    fn as_any(&self) -> &dyn Any;
    /// Mutable upcast.
    fn as_any_mut(&mut self) -> &mut dyn Any;
}

/// A typed array that lives on a device. Created only by that device.
/// Contents cross to the host only through [`Device::download`].
pub struct Buffer {
    owner: u64,
    dtype: Dtype,
    len: usize,
    storage: Box<dyn Storage>,
}

impl Buffer {
    /// Wraps device storage. For [`Device`] implementors.
    #[must_use]
    pub fn new(
        owner: u64,
        dtype: Dtype,
        len: usize,
        storage: Box<dyn Storage>,
    ) -> Self {
        Self {
            owner,
            dtype,
            len,
            storage,
        }
    }

    /// Number of elements.
    #[must_use]
    pub const fn len(&self) -> usize {
        self.len
    }

    /// Whether the buffer has no elements.
    #[must_use]
    pub const fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Element type.
    #[must_use]
    pub const fn dtype(&self) -> Dtype {
        self.dtype
    }

    /// The [`DeviceInfo`]-independent unique number of the owning device.
    #[must_use]
    pub const fn owner(&self) -> u64 {
        self.owner
    }

    /// The device-private storage.
    #[must_use]
    pub fn storage(&self) -> &dyn Storage {
        &*self.storage
    }

    /// The device-private storage, mutably.
    pub fn storage_mut(&mut self) -> &mut dyn Storage {
        &mut *self.storage
    }
}

impl fmt::Debug for Buffer {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        f.debug_struct("Buffer")
            .field("owner", &self.owner)
            .field("dtype", &self.dtype)
            .field("len", &self.len)
            .finish_non_exhaustive()
    }
}

/// A kernel compiled by a device.
pub trait CompiledKernel: Send + Sync {
    /// The program it was compiled from.
    fn ir(&self) -> &KernelIr;
    /// Upcast for the owning device.
    fn as_any(&self) -> &dyn Any;
}

/// A reduction.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ReduceOp {
    /// Sum.
    Sum,
    /// Product.
    Prod,
    /// Minimum (NaN if any element is NaN).
    Min,
    /// Maximum (NaN if any element is NaN).
    Max,
}

impl ReduceOp {
    /// The neutral element.
    #[must_use]
    pub const fn identity(self) -> f64 {
        match self {
            | Self::Sum => 0.0,
            | Self::Prod => 1.0,
            | Self::Min => f64::INFINITY,
            | Self::Max => f64::NEG_INFINITY,
        }
    }

    /// `acc ∘ x`.
    #[inline]
    #[must_use]
    pub fn combine(
        self,
        acc: f64,
        x: f64,
    ) -> f64 {
        match self {
            | Self::Sum => acc + x,
            | Self::Prod => acc * x,
            | Self::Min => {
                if acc.is_nan() || x.is_nan() {
                    f64::NAN
                } else {
                    acc.min(x)
                }
            },
            | Self::Max => {
                if acc.is_nan() || x.is_nan() {
                    f64::NAN
                } else {
                    acc.max(x)
                }
            },
        }
    }
}

static NEXT_UID: AtomicU64 = AtomicU64::new(1);

/// A fresh owner number for a [`Buffer`]'s device. Each device instance takes
/// one at construction.
#[must_use]
pub fn next_uid() -> u64 {
    NEXT_UID.fetch_add(1, Ordering::Relaxed)
}

/// An execution device.
///
/// Implementations must be usable from several threads. Operations may be
/// asynchronous; [`Device::download`] and [`Device::synchronize`] are the
/// points at which their effects are visible.
pub trait Device: Send + Sync {
    /// Static description.
    fn info(&self) -> &DeviceInfo;

    /// The number identifying this instance as the owner of its buffers.
    fn uid(&self) -> u64;

    /// A zero-filled buffer of `len` elements.
    ///
    /// # Errors
    /// [`DeviceError::Unsupported`] for a data type the device lacks,
    /// [`DeviceError::OutOfMemory`].
    fn alloc(
        &self,
        len: usize,
        dtype: Dtype,
    ) -> Result<Buffer, DeviceError>;

    /// Host to device transfer (converting to `dtype`).
    ///
    /// # Errors
    /// As [`Device::alloc`].
    fn upload(
        &self,
        host: &[f64],
        dtype: Dtype,
    ) -> Result<Buffer, DeviceError>;

    /// Device to host transfer; `out.len()` must equal `buffer.len()`.
    ///
    /// # Errors
    /// [`DeviceError::Mismatch`] on a foreign buffer or wrong length.
    fn download(
        &self,
        buffer: &Buffer,
        out: &mut [f64],
    ) -> Result<(), DeviceError>;

    /// Copies `len` elements from `src[src_at..]` to `dst[dst_at..]`, both on
    /// this device and of one data type.
    ///
    /// The default goes through the host (download both, splice, upload), so
    /// it is correct on any device; a device overrides it to keep the data
    /// where it is.
    ///
    /// # Errors
    /// [`DeviceError::Mismatch`] on foreign buffers, different data types or
    /// a range outside either buffer.
    fn copy(
        &self,
        src: &Buffer,
        src_at: usize,
        dst: &mut Buffer,
        dst_at: usize,
        len: usize,
    ) -> Result<(), DeviceError> {
        check_copy(self.uid(), src, src_at, dst, dst_at, len)?;
        let mut from = crate::kernels::reuse::f64_scratch(src.len());
        from.resize(src.len(), 0.0);
        self.download(src, &mut from)?;
        let mut to = crate::kernels::reuse::f64_scratch(dst.len());
        to.resize(dst.len(), 0.0);
        self.download(dst, &mut to)?;
        to[dst_at..dst_at + len].copy_from_slice(&from[src_at..src_at + len]);
        *dst = self.upload(&to, dst.dtype())?;
        Ok(())
    }

    /// Compiles a kernel. Implementations cache by
    /// [`KernelIr::structural_hash`].
    ///
    /// # Errors
    /// [`DeviceError::InvalidKernel`], [`DeviceError::Unsupported`].
    fn compile(
        &self,
        ir: &KernelIr,
    ) -> Result<Arc<dyn CompiledKernel>, DeviceError>;

    /// Runs `kernel` for `rows` rows. `input` holds `ir.inputs` columns of
    /// `rows` elements (column-major), `output` `ir.outputs.len()` columns.
    ///
    /// # Errors
    /// [`DeviceError::Mismatch`] on foreign buffers or wrong sizes.
    fn launch(
        &self,
        kernel: &dyn CompiledKernel,
        rows: usize,
        input: &Buffer,
        params: &[f64],
        output: &mut Buffer,
    ) -> Result<(), DeviceError>;

    /// Repeats one square kernel, alternating the read and write buffers.
    /// The first buffer holds the initial state. The final state is in the
    /// second buffer after an odd step count and the first after an even count.
    ///
    /// # Errors
    /// Rejects incompatible field buffers and propagates launch failures.
    /// A failure can leave the buffers partially updated.
    fn launch_repeated(
        &self,
        kernel: &dyn CompiledKernel,
        rows: usize,
        buffers: [&mut Buffer; 2],
        params: &[f64],
        steps: usize,
    ) -> Result<(), DeviceError> {
        let [a, b] = buffers;
        check_launch(self.uid(), kernel.ir(), rows, a, b)?;
        check_launch(self.uid(), kernel.ir(), rows, b, a)?;
        for step in 0..steps {
            let (source, target) = if step % 2 == 0 {
                (&*a, &mut *b)
            } else {
                (&*b, &mut *a)
            };
            self.launch(kernel, rows, source, params, target)?;
        }
        Ok(())
    }

    /// Runs `kernel` for `rows` rows over input columns of independent
    /// lengths: `input` holds the columns concatenated, column `i` having
    /// `lens[i]` elements, and `output` holds `ir.outputs.len()` columns of
    /// `rows` elements. This is the general entry point; [`Device::launch`]
    /// is the case in which every column has one element per row.
    ///
    /// The default implementation forwards exactly that case to `launch` and
    /// refuses the rest, so a device written before structured kernels
    /// existed keeps working and says what it cannot do.
    ///
    /// # Errors
    /// [`DeviceError::Mismatch`] on foreign buffers or wrong sizes,
    /// [`DeviceError::Unsupported`] unless `info().ops.structured`.
    fn launch_cols(
        &self,
        kernel: &dyn CompiledKernel,
        rows: usize,
        input: &Buffer,
        lens: &[usize],
        params: &[f64],
        output: &mut Buffer,
    ) -> Result<(), DeviceError> {
        let ir = kernel.ir();
        if ir.is_elementwise() && lens.len() == ir.inputs && lens.iter().all(|&l| l == rows) {
            return self.launch(kernel, rows, input, params, output);
        }
        Err(DeviceError::Unsupported(format!(
            "device `{}` does not run structured kernels (launch_cols)",
            self.info().id
        )))
    }

    /// Reduces a whole buffer to one number.
    ///
    /// # Errors
    /// [`DeviceError::Unsupported`] unless `info().ops.reduce`.
    fn reduce(
        &self,
        _op: ReduceOp,
        _input: &Buffer,
    ) -> Result<f64, DeviceError> {
        Err(DeviceError::Unsupported("reduce".into()))
    }

    /// `c = a * b` for row-major `a` (`m x k`), `b` (`k x n`), `c` (`m x n`).
    ///
    /// # Errors
    /// [`DeviceError::Unsupported`] unless `info().ops.matmul`.
    fn matmul(
        &self,
        _a: &Buffer,
        _b: &Buffer,
        _c: &mut Buffer,
        _m: usize,
        _k: usize,
        _n: usize,
    ) -> Result<(), DeviceError> {
        Err(DeviceError::Unsupported("matmul".into()))
    }

    /// Waits for submitted work.
    ///
    /// # Errors
    /// [`DeviceError::Backend`].
    fn synchronize(&self) -> Result<(), DeviceError> {
        Ok(())
    }
}

/// Checks the buffers and sizes of a launch. For implementors.
///
/// # Errors
/// [`DeviceError::Mismatch`].
pub fn check_launch(
    uid: u64,
    ir: &KernelIr,
    rows: usize,
    input: &Buffer,
    output: &Buffer,
) -> Result<(), DeviceError> {
    let bad = |m: String| Err(DeviceError::Mismatch(m));
    if input.owner != uid || output.owner != uid {
        return bad("a buffer belongs to another device; transfer it explicitly".into());
    }
    let want_in = ir.inputs.checked_mul(rows);
    let want_out = ir.outputs.len().checked_mul(rows);
    if want_in != Some(input.len) {
        return bad(format!(
            "input has {} elements, {} columns of {rows} rows need {:?}",
            input.len, ir.inputs, want_in
        ));
    }
    if want_out != Some(output.len) {
        return bad(format!(
            "output has {} elements, {} columns of {rows} rows need {:?}",
            output.len,
            ir.outputs.len(),
            want_out
        ));
    }
    Ok(())
}

/// Checks the arguments of a [`Device::copy`]. For implementors.
///
/// # Errors
/// [`DeviceError::Mismatch`].
pub fn check_copy(
    uid: u64,
    src: &Buffer,
    src_at: usize,
    dst: &Buffer,
    dst_at: usize,
    len: usize,
) -> Result<(), DeviceError> {
    let bad = |m: &str| Err(DeviceError::Mismatch(m.into()));
    if src.owner != uid || dst.owner != uid {
        return bad("a buffer belongs to another device; transfer it explicitly");
    }
    if src.dtype != dst.dtype {
        return bad("copy between buffers of different data types");
    }
    let fits = |at: usize, total: usize| at.checked_add(len).is_some_and(|end| end <= total);
    if !fits(src_at, src.len) || !fits(dst_at, dst.len) {
        return bad("copy range is outside a buffer");
    }
    Ok(())
}

/// Checks the buffers and sizes of a [`Device::launch_cols`]. For
/// implementors.
///
/// # Errors
/// [`DeviceError::Mismatch`]; [`DeviceError::Unsupported`] when a length
/// does not fit the 32-bit indices every device shares.
pub fn check_launch_cols(
    uid: u64,
    ir: &KernelIr,
    rows: usize,
    input: &Buffer,
    lens: &[usize],
    output: &Buffer,
) -> Result<(), DeviceError> {
    let bad = |m: String| Err(DeviceError::Mismatch(m));
    if input.owner != uid || output.owner != uid {
        return bad("a buffer belongs to another device; transfer it explicitly".into());
    }
    if lens.len() != ir.inputs {
        return bad(format!(
            "kernel has {} input columns, {} lengths given",
            ir.inputs,
            lens.len()
        ));
    }
    let total = lens.iter().try_fold(0_usize, |acc, &l| acc.checked_add(l));
    if total != Some(input.len) {
        return bad(format!(
            "input has {} elements, the column lengths add up to {total:?}",
            input.len
        ));
    }
    let want_out = ir.outputs.len().checked_mul(rows);
    if want_out != Some(output.len) {
        return bad(format!(
            "output has {} elements, {} columns of {rows} rows need {want_out:?}",
            output.len,
            ir.outputs.len()
        ));
    }
    let limit = i32::MAX as usize;
    if rows > limit || input.len > limit {
        return Err(DeviceError::Unsupported(
            "a launch is limited to 2^31 - 1 rows and input elements (32-bit indices)".into(),
        ));
    }
    Ok(())
}

/// The registered devices.
pub struct DeviceRegistry {
    devices: RwLock<Vec<Arc<dyn Device>>>,
}

impl Default for DeviceRegistry {
    fn default() -> Self {
        Self::new()
    }
}

impl DeviceRegistry {
    /// A registry holding the built-in CPU devices (and, with feature
    /// `gpu-wgpu`, every adapter wgpu finds; none is not an error).
    #[must_use]
    pub fn new() -> Self {
        let r = Self::cpu_only();
        #[cfg(feature = "gpu-wgpu")]
        for device in gpu::probe() {
            let _ = r.register(device);
        }
        r
    }

    pub(crate) fn cpu_only() -> Self {
        let registry = Self::empty();
        let _ = registry.register(Arc::new(CpuDevice::sequential()));
        let _ = registry.register(Arc::new(CpuDevice::parallel()));
        registry
    }

    /// A registry with no devices.
    #[must_use]
    pub const fn empty() -> Self {
        Self {
            devices: RwLock::new(Vec::new()),
        }
    }

    /// Adds a device.
    ///
    /// # Errors
    /// [`DeviceError::Mismatch`] when the id is taken.
    pub fn register(
        &self,
        device: Arc<dyn Device>,
    ) -> Result<(), DeviceError> {
        let mut guard = self
            .devices
            .write()
            .map_err(|_| DeviceError::Backend("registry poisoned".into()))?;
        if guard.iter().any(|d| d.info().id == device.info().id) {
            return Err(DeviceError::Mismatch(format!(
                "device `{}` is already registered",
                device.info().id
            )));
        }
        guard.push(device);
        drop(guard);
        Ok(())
    }

    /// Descriptions of every device, in registration order.
    #[must_use]
    pub fn list(&self) -> Vec<DeviceInfo> {
        self.devices
            .read()
            .map_or_default(|devices| devices.iter().map(|device| device.info().clone()).collect())
    }

    /// The device with this id.
    #[must_use]
    pub fn get(
        &self,
        id: &str,
    ) -> Option<Arc<dyn Device>> {
        self.devices
            .read()
            .ok()?
            .iter()
            .find(|d| d.info().id == id)
            .cloned()
    }

    /// The first device of a kind.
    #[must_use]
    pub fn first_of(
        &self,
        kind: &DeviceKind,
    ) -> Option<Arc<dyn Device>> {
        self.devices
            .read()
            .ok()?
            .iter()
            .find(|d| &d.info().kind == kind)
            .cloned()
    }

    /// The device to use when the caller names none: the first GPU, else the
    /// parallel CPU with at least two workers, else the sequential CPU or
    /// any registered device.
    #[must_use]
    pub fn default_device(&self) -> Option<Arc<dyn Device>> {
        self.default_allowed_device(true)
    }

    pub(crate) fn default_allowed_device(
        &self,
        allow_gpu: bool,
    ) -> Option<Arc<dyn Device>> {
        let guard = self.devices.read().ok()?;
        guard
            .iter()
            .find(|d| allow_gpu && matches!(d.info().kind, DeviceKind::Gpu(_)))
            .or_else(|| {
                guard
                    .iter()
                    .find(|d| d.info().kind == DeviceKind::CpuParallel)
                    .filter(|_| crate::execution::cpu_threads() > 1)
            })
            .or_else(|| guard.iter().find(|d| d.info().kind == DeviceKind::Cpu))
            .or_else(|| guard.first().filter(|_| allow_gpu))
            .cloned()
    }
}

/// The process-wide registry (created on first use).
#[must_use]
pub fn registry() -> &'static DeviceRegistry {
    static REGISTRY: OnceLock<DeviceRegistry> = OnceLock::new();
    REGISTRY.get_or_init(DeviceRegistry::new)
}

pub(crate) fn registry_for_source() -> &'static DeviceRegistry {
    static CPU_REGISTRY: OnceLock<DeviceRegistry> = OnceLock::new();
    if super::access::gpu_allowed() {
        registry()
    } else {
        CPU_REGISTRY.get_or_init(DeviceRegistry::cpu_only)
    }
}

/// The device kinds this *build* can offer, as [`DeviceKind::tag`]s.
///
/// A compile-time fact (it does not probe hardware), so it can go in the kernel
/// manifest. `gpu-wgpu` here means the build can drive GPUs; whether one is
/// present is answered by `registry().list()`.
#[must_use]
pub fn build_devices() -> Vec<String> {
    let mut v = vec![DeviceKind::Cpu.tag(), DeviceKind::CpuParallel.tag()];
    if cfg!(feature = "gpu-wgpu") {
        v.push(DeviceKind::Gpu(GpuApi::Wgpu).tag());
    }
    v
}

// --- host-side conveniences built on the trait --------------------------------

fn pack_columns_into(
    columns: &[&[f64]],
    flat: &mut Vec<f64>,
) -> Result<usize, DeviceError> {
    let rows = columns.first().map_or(0, |c| c.len());
    if columns.iter().any(|c| c.len() != rows) {
        return Err(DeviceError::Mismatch("columns differ in length".into()));
    }
    flat.clear();
    flat.reserve(rows * columns.len());
    for c in columns {
        flat.extend_from_slice(c);
    }
    Ok(rows)
}

/// Packs columns into one column-major host vector.
///
/// # Errors
/// [`DeviceError::Mismatch`] when the columns differ in length.
pub fn pack_columns(columns: &[&[f64]]) -> Result<(Vec<f64>, usize), DeviceError> {
    let mut flat = Vec::new();
    let rows = pack_columns_into(columns, &mut flat)?;
    Ok((flat, rows))
}

/// Upload, launch, download: `columns[i][row]` in, one vector per output out.
/// The simple path; hold [`Buffer`]s yourself to keep data on the device
/// between launches.
///
/// # Errors
/// Any [`DeviceError`].
pub fn map_columns(
    device: &dyn Device,
    ir: &KernelIr,
    columns: &[&[f64]],
    params: &[f64],
) -> Result<Vec<Vec<f64>>, DeviceError> {
    if columns.len() != ir.inputs {
        return Err(DeviceError::Mismatch(format!(
            "kernel has {} inputs, {} columns given",
            ir.inputs,
            columns.len()
        )));
    }
    let dtype = preferred_dtype(device.info());
    let kernel = device.compile(ir)?;
    let total_in = columns.first().map_or(0, |c| c.len()) * columns.len();
    let mut buf = crate::kernels::reuse::f64_scratch(total_in.max(ir.outputs.len()));
    let rows = if columns.is_empty() {
        0
    } else {
        pack_columns_into(columns, &mut buf)?
    };
    let input = device.upload(&buf, dtype)?;
    let mut output = device.alloc(ir.outputs.len() * rows, dtype)?;
    device.launch(&*kernel, rows, &input, params, &mut output)?;
    buf.resize(output.len(), 0.0);
    device.download(&output, &mut buf)?;
    Ok(if rows == 0 {
        vec![Vec::new(); ir.outputs.len()]
    } else {
        buf.chunks(rows).map(<[f64]>::to_vec).collect()
    })
}

/// Epsilon used for tolerances on the device: `2^-23` for `F32`,
/// `2^-52` for native `F64` and `2^-44` for double-single emulation.
#[must_use]
pub fn dtype_epsilon(
    info: &DeviceInfo,
    dtype: Dtype,
) -> f64 {
    match dtype {
        | Dtype::F32 => f64::from(f32::EPSILON),
        | Dtype::F64 if info.emulated_f64 => 2.0_f64.powi(-44),
        | Dtype::F64 => f64::EPSILON,
    }
}

/// `F64` when the device has it, else `F32`.
#[must_use]
pub fn preferred_dtype(info: &DeviceInfo) -> Dtype {
    if info.dtypes.contains(&Dtype::F64) {
        Dtype::F64
    } else {
        Dtype::F32
    }
}

/// Integrates `y' = f([t,] y; params)` for many initial conditions at once
/// with fixed-step RK4, entirely through [`Device::launch`].
///
/// `y0[i][row]` is state variable `i` of trajectory `row`. Returns the states
/// at `t1` in the same layout. The step kernel ([`rk4_step`]) is compiled once;
/// each of the `steps` launches advances every trajectory by
/// `(t1 - t0) / steps`. Trajectories are independent, so the result for a row
/// does not depend on the rest of the batch.
///
/// # Errors
/// Any [`DeviceError`]; [`DeviceError::Mismatch`] for `steps == 0`.
pub fn ensemble_rk4(
    device: &dyn Device,
    rhs: &KernelIr,
    params: &[f64],
    y0: &[&[f64]],
    t0: f64,
    t1: f64,
    steps: usize,
) -> Result<Vec<Vec<f64>>, DeviceError> {
    if steps == 0 {
        return Err(DeviceError::Mismatch("steps must be positive".into()));
    }
    if params.len() != rhs.params {
        return Err(DeviceError::Mismatch(format!(
            "rhs has {} parameters, {} given",
            rhs.params,
            params.len()
        )));
    }
    let n = y0.len();
    let step = rk4_step(rhs, n)?;
    let total = y0
        .first()
        .map_or(0, |c| c.len())
        .checked_mul(n)
        .ok_or_else(|| DeviceError::Mismatch("RK4 ensemble state size overflows".into()))?;
    let mut buf = crate::kernels::reuse::f64_scratch(total);
    let rows = pack_columns_into(y0, &mut buf)?;
    let dtype = preferred_dtype(device.info());
    let kernel = device.compile(&step)?;
    let mut a = device.upload(&buf, dtype)?;
    let mut b = device.alloc(n * rows, dtype)?;
    let h = (t1 - t0) / steps as f64;
    let mut p = params.to_vec();
    p.extend([t0, h]);
    let (t_at, h_at) = (params.len(), params.len() + 1);
    if rhs.inputs == n {
        device.launch_repeated(&*kernel, rows, [&mut a, &mut b], &p, steps)?;
        if !steps.is_multiple_of(2) {
            std::mem::swap(&mut a, &mut b);
        }
    } else {
        for s in 0..steps {
            // Recompute time from the step number to avoid accumulated drift.
            p[t_at] = t0 + h * s as f64;
            p[h_at] = h;
            device.launch(&*kernel, rows, &a, &p, &mut b)?;
            std::mem::swap(&mut a, &mut b);
        }
    }
    buf.resize(n * rows, 0.0);
    device.download(&a, &mut buf)?;
    Ok(if rows == 0 {
        vec![Vec::new(); n]
    } else {
        buf.chunks(rows).map(<[f64]>::to_vec).collect()
    })
}

// --- Backend integration --------------------------------------------------------

/// A [`Backend`] whose compiled functions run batches on a [`Device`].
///
/// Single-point calls still work (a one-row launch) but are slow on a GPU;
/// the benefit is in `call_batch` / `eval_batch`. Programs the device cannot
/// run (operator calls, extern functions: [`KernelIr::from_tape`]) fall back
/// to the host tape interpreter, so compilation never fails because of the
/// device.
#[derive(Clone)]
pub struct DeviceBackend {
    device: Arc<dyn Device>,
    require_device: bool,
}

impl DeviceBackend {
    /// A backend executing on `device`.
    #[must_use]
    pub fn new(device: Arc<dyn Device>) -> Self {
        Self {
            device,
            require_device: false,
        }
    }

    pub(super) fn requiring_device(device: Arc<dyn Device>) -> Self {
        Self {
            device,
            require_device: true,
        }
    }
}

impl fmt::Debug for DeviceBackend {
    fn fmt(
        &self,
        f: &mut fmt::Formatter<'_>,
    ) -> fmt::Result {
        write!(f, "DeviceBackend({})", self.device.info().id)
    }
}

struct DeviceProgram {
    device: Arc<dyn Device>,
    kernel: Arc<dyn CompiledKernel>,
}

impl DeviceProgram {
    fn pack_and_launch(
        &self,
        columns: &[&[f64]],
        params: &[f64],
        rows: usize,
    ) -> Result<Buffer, DeviceError> {
        let ir = self.kernel.ir();
        let dtype = preferred_dtype(self.device.info());
        let mut flat = crate::kernels::reuse::f64_scratch(rows * ir.inputs);
        for i in 0..ir.inputs {
            let column = columns.get(i).copied().unwrap_or(&[]);
            let take = rows.min(column.len());
            flat.extend_from_slice(&column[..take]);
            if take < rows {
                let new_len = flat.len() + (rows - take);
                flat.resize(new_len, f64::NAN);
            }
        }
        let input = self.device.upload(&flat, dtype)?;
        drop(flat);
        let mut output = self.device.alloc(ir.outputs.len() * rows, dtype)?;
        self.device
            .launch(&*self.kernel, rows, &input, params, &mut output)?;
        Ok(output)
    }

    fn run_into(
        &self,
        columns: &[&[f64]],
        params: &[f64],
        out: &mut [&mut [f64]],
        rows: usize,
    ) -> Result<(), DeviceError> {
        if rows == 0 {
            return Ok(());
        }
        let output = self.pack_and_launch(columns, params, rows)?;
        let outputs = self.kernel.ir().outputs.len();
        if outputs == 1 && out.len() == 1 {
            self.device.download(&output, &mut out[0][..rows])?;
            return Ok(());
        }
        let mut host = crate::kernels::reuse::f64_scratch(output.len());
        host.resize(output.len(), 0.0);
        self.device.download(&output, &mut host)?;
        for (dst, src) in out.iter_mut().zip(host.chunks(rows)) {
            dst[..rows].copy_from_slice(src);
        }
        Ok(())
    }
}

impl CompiledMulti for DeviceProgram {
    fn inputs(&self) -> usize {
        self.kernel.ir().inputs
    }

    fn params(&self) -> usize {
        self.kernel.ir().params
    }

    fn outputs(&self) -> usize {
        self.kernel.ir().outputs.len()
    }

    fn eval(
        &self,
        inputs: &[f64],
        params: &[f64],
        out: &mut [f64],
    ) {
        let mut col_stack: [&[f64]; 16] = [&[]; 16];
        let col_heap: Vec<&[f64]>;
        let cols: &[&[f64]] = if inputs.len() <= col_stack.len() {
            for (dst, src) in col_stack.iter_mut().zip(inputs) {
                *dst = std::slice::from_ref(src);
            }
            &col_stack[..inputs.len()]
        } else {
            col_heap = inputs.iter().map(std::slice::from_ref).collect();
            &col_heap
        };
        let outputs = self.kernel.ir().outputs.len();
        if out.len() == outputs {
            if let Ok(output) = self.pack_and_launch(cols, params, 1)
                && self.device.download(&output, out).is_ok()
            {
                return;
            }
            out.fill(f64::NAN);
            return;
        }
        let mut host_stack = [f64::NAN; 16];
        let mut host_heap = Vec::new();
        let host: &mut [f64] = if outputs <= host_stack.len() {
            &mut host_stack[..outputs]
        } else {
            host_heap.resize(outputs, f64::NAN);
            &mut host_heap
        };
        if let Ok(output) = self.pack_and_launch(cols, params, 1)
            && self.device.download(&output, host).is_ok()
        {
            for (slot, val) in out
                .iter_mut()
                .zip(host.iter().chain(std::iter::repeat(&f64::NAN)))
            {
                *slot = *val;
            }
        } else {
            out.fill(f64::NAN);
        }
    }

    fn eval_batch(
        &self,
        columns: &[&[f64]],
        params: &[f64],
        out: &mut [&mut [f64]],
    ) {
        let rows = out.iter().map(|o| o.len()).min().unwrap_or(0);
        if self.run_into(columns, params, out, rows).is_err() {
            for dst in out.iter_mut() {
                dst.fill(f64::NAN);
            }
        }
    }
}

struct SingleOutput(Box<dyn CompiledMulti>);

impl Compiled for SingleOutput {
    fn arity(&self) -> usize {
        self.0.inputs()
    }

    fn call(
        &self,
        args: &[f64],
    ) -> f64 {
        let mut out = [f64::NAN];
        self.0.eval(args, &[], &mut out);
        out[0]
    }

    fn call_batch(
        &self,
        columns: &[&[f64]],
        out: &mut [f64],
    ) {
        self.0.eval_batch(columns, &[], &mut [out]);
    }
}

impl Backend for DeviceBackend {
    fn compute_device(&self) -> Option<&dyn Device> {
        Some(self.device.as_ref())
    }

    fn uses_gpu(&self) -> bool {
        !matches!(
            self.device.info().kind,
            DeviceKind::Cpu | DeviceKind::CpuParallel
        )
    }

    fn selector(&self) -> &str {
        &self.device.info().id
    }

    fn native_program_budget(&self) -> Option<super::NativeProgramBudget> {
        if !self.require_device {
            return None;
        }
        match self.device.info().kind {
            | DeviceKind::Custom(_) => None,
            | DeviceKind::Gpu(_) => Some(super::NATIVE_CODE_BUDGET),
            | DeviceKind::Cpu | DeviceKind::CpuParallel if cfg!(feature = "jit") => {
                Some(super::NATIVE_CODE_BUDGET)
            },
            | DeviceKind::Cpu | DeviceKind::CpuParallel => Some(super::NATIVE_TAPE_BUDGET),
        }
    }

    fn name(&self) -> &'static str {
        "device"
    }

    fn compile(
        &self,
        graph: &Graph,
        root: NodeId,
        inputs: &[SymbolId],
    ) -> Result<Box<dyn Compiled>, BackendError> {
        let multi = self.compile_multi(graph, &[root], inputs, &[])?;
        Ok(Box::new(SingleOutput(multi)))
    }

    fn compile_multi(
        &self,
        graph: &Graph,
        roots: &[NodeId],
        inputs: &[SymbolId],
        params: &[SymbolId],
    ) -> Result<Box<dyn CompiledMulti>, BackendError> {
        let t = tape::lower(graph, roots, inputs, params)?.optimise();
        let program = KernelIr::from_tape(&t)
            .and_then(|ir| self.device.compile(&ir))
            .map(|kernel| {
                DeviceProgram {
                    device: self.device.clone(),
                    kernel,
                }
            });
        let boxed: Box<dyn CompiledMulti> = match program {
            | Ok(p) => Box::new(p),
            | Err(error) if self.require_device => {
                return Err(BackendError::Codegen(format!(
                    "{}: {error}",
                    self.selector()
                )));
            },
            | Err(_) => Box::new(TapeFunction::from_tape(t)),
        };
        Ok(boxed)
    }
}
