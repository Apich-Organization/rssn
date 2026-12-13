//! The wgpu device (feature `gpu-wgpu`).
//!
//! Kernels are emitted as WGSL by [`super::wgsl`] and run as compute shaders.
//!
//! Two element types are supported. [`Dtype::F32`] computes in single
//! precision, so results differ from the CPU devices by single-precision
//! rounding. [`Dtype::F64`] is **emulated** with double-single arithmetic
//! ([`super::ds`]): every element is a pair of `f32` (8 bytes), kernels are
//! emitted by [`super::ds::emit_wgsl_ds`], and the result carries about 48
//! significant bits (relative error near `1e-14`, the exponent range of
//! `f32`). The device reports `emulated_f64`, and a kernel is compiled for
//! the pair layout on its first launch with `F64` buffers. Mixing the two
//! types in one launch is a [`DeviceError::Mismatch`].
//!
//! Adapters are discovered by [`probe`], which never fails: a machine with no
//! usable adapter simply registers no GPU device. Validation errors raised
//! while creating a pipeline are caught in an error scope and returned as
//! [`DeviceError::Backend`]; errors that wgpu reports later (uncaptured) are
//! remembered and returned by the next [`Device::synchronize`] /
//! [`Device::download`].
//!
//! There is no `unsafe` here: byte views of `f32` slices go through
//! `bytemuck`.

use std::any::Any;
use std::collections::HashMap;
use std::collections::VecDeque;
use std::sync::Arc;
use std::sync::Mutex;
use wgpu::DeviceType;

use super::Buffer;
use super::CompiledKernel;
use super::Device;
use super::DeviceError;
use super::DeviceInfo;
use super::DeviceKind;
use super::DeviceOps;
use super::Dtype;
use super::GpuApi;
use super::KernelIr;
use super::Storage;
use super::check_launch_cols;
use super::ds;
use super::emit::EmitOptions;
use super::emit::Precision;
use super::emit::Target;
use super::next_uid;
use super::wgsl::WgslOptions;
use super::wgsl::emit_wgsl;

const WORKGROUP: u32 = 64;
const MAX_GROUPS_X: u32 = 65_535;
const MAX_CACHED_KERNELS: usize = 64;
const DISPATCHES_PER_SUBMISSION: usize = 32;
const MAX_QUEUED_SUBMISSIONS: usize = 8;

#[derive(Default)]
struct KernelLruCache {
    entries: HashMap<u64, (Arc<GpuKernel>, u64)>,
    order: VecDeque<(u64, u64)>,
    next_tick: u64,
}

struct GpuStorage {
    buffer: wgpu::Buffer,
}

impl Storage for GpuStorage {
    fn as_any(&self) -> &dyn Any {
        self
    }

    fn as_any_mut(&mut self) -> &mut dyn Any {
        self
    }
}

struct GpuKernel {
    ir: KernelIr,
    pipeline: wgpu::ComputePipeline,
    /// The double-single pipeline, built on the first `F64` launch.
    pair: Mutex<Option<wgpu::ComputePipeline>>,
}

impl CompiledKernel for GpuKernel {
    fn ir(&self) -> &KernelIr {
        &self.ir
    }

    fn as_any(&self) -> &dyn Any {
        self
    }
}

struct Dispatch {
    pipeline: wgpu::ComputePipeline,
    params: wgpu::Buffer,
    dims: wgpu::Buffer,
    columns: wgpu::Buffer,
    groups: [u32; 2],
}

impl Dispatch {
    fn encode(
        &self,
        encoder: &mut wgpu::CommandEncoder,
        bind: &wgpu::BindGroup,
    ) {
        let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
            label: None,
            timestamp_writes: None,
        });
        pass.set_pipeline(&self.pipeline);
        pass.set_bind_group(0, bind, &[]);
        pass.dispatch_workgroups(self.groups[0], self.groups[1], 1);
    }
}

/// One wgpu adapter as a [`Device`].
pub struct WgpuDevice {
    info: DeviceInfo,
    adapter_type: DeviceType,
    uid: u64,
    device: wgpu::Device,
    queue: wgpu::Queue,
    layout: wgpu::BindGroupLayout,
    pipeline_layout: wgpu::PipelineLayout,
    cache: Mutex<KernelLruCache>,
    late_error: Arc<Mutex<Option<String>>>,
}

pub(crate) fn instance_descriptor(backends: wgpu::Backends) -> wgpu::InstanceDescriptor {
    let mut desc = wgpu::InstanceDescriptor::new_without_display_handle();
    desc.backends = backends;
    // Concurrent device creation on Linux can crash the Vulkan loader in
    // vkSetDebugUtilsObjectNameEXT, even for wgpu's internal staging buffers.
    // Keep validation and wgpu diagnostics, but omit driver-facing labels.
    if cfg!(target_os = "linux") && backends.contains(wgpu::Backends::VULKAN) {
        desc.flags.insert(wgpu::InstanceFlags::DISCARD_HAL_LABELS);
    }
    desc
}

/// Usable wgpu adapters in device preference order.
///
/// Device IDs keep the original wgpu enumeration ordinal. Adapters in the
/// same class keep their enumeration order. Software adapters are marked in
/// their names.
#[must_use]
pub fn probe() -> Vec<Arc<dyn Device>> {
    let default_backends = if cfg!(target_os = "windows") {
        wgpu::Backends::DX12
    } else {
        wgpu::Backends::PRIMARY
    };
    let backends = wgpu::Backends::from_env().unwrap_or(default_backends);
    let instance = wgpu::Instance::new(instance_descriptor(backends));
    let adapters = pollster::block_on(instance.enumerate_adapters(backends));
    let mut devices = adapters
        .into_iter()
        .enumerate()
        .filter_map(|(ordinal, adapter)| WgpuDevice::new(&adapter, ordinal).ok().map(Arc::new))
        .collect::<Vec<_>>();
    devices.sort_by_key(|device| adapter_priority(device.adapter_type));
    devices
        .into_iter()
        .map(|device| device as Arc<dyn Device>)
        .collect()
}

const fn adapter_priority(kind: DeviceType) -> u8 {
    match kind {
        | DeviceType::DiscreteGpu => 0,
        | DeviceType::IntegratedGpu => 1,
        | DeviceType::Other => 2,
        | DeviceType::VirtualGpu => 3,
        | DeviceType::Cpu => 4,
    }
}

const fn storage_entry(
    binding: u32,
    read_only: bool,
) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Storage { read_only },
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}

impl WgpuDevice {
    /// Opens `adapter`.
    ///
    /// # Errors
    /// [`DeviceError::Backend`] when the device cannot be created.
    pub fn new(
        adapter: &wgpu::Adapter,
        ordinal: usize,
    ) -> Result<Self, DeviceError> {
        let ainfo = adapter.get_info();
        let (device, queue) =
            pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor::default()))
                .map_err(|e| DeviceError::Backend(e.to_string()))?;
        let limits = device.limits();
        let late_error = Arc::new(Mutex::new(None));
        {
            let sink = late_error.clone();
            device.on_uncaptured_error(Arc::new(move |e: wgpu::Error| {
                if let Ok(mut slot) = sink.lock() {
                    *slot = Some(e.to_string());
                }
            }));
        }
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("rssn"),
            entries: &[
                storage_entry(0, true),
                storage_entry(1, true),
                storage_entry(2, false),
                wgpu::BindGroupLayoutEntry {
                    binding: 3,
                    visibility: wgpu::ShaderStages::COMPUTE,
                    ty: wgpu::BindingType::Buffer {
                        ty: wgpu::BufferBindingType::Uniform,
                        has_dynamic_offset: false,
                        min_binding_size: None,
                    },
                    count: None,
                },
                // The column table: (offset, length) per input column.
                storage_entry(4, true),
            ],
        });
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("rssn"),
            bind_group_layouts: &[Some(&layout)],
            immediate_size: 0,
        });
        let software = ainfo.device_type == DeviceType::Cpu;
        let info = DeviceInfo {
            id: format!("gpu:wgpu:{ordinal}"),
            name: format!(
                "{}{} ({:?})",
                ainfo.name,
                if software {
                    " [software]"
                } else {
                    ""
                },
                ainfo.backend
            ),
            kind: DeviceKind::Gpu(GpuApi::Wgpu),
            dtypes: vec![Dtype::F32, Dtype::F64],
            ops: DeviceOps {
                elementwise: true,
                // Both are kernels (`super::array`), not hand-written
                // shaders: a device that runs structured kernels has them.
                reduce: true,
                matmul: true,
                structured: true,
            },
            parallelism: limits.max_compute_invocations_per_workgroup as usize,
            // Kernel buffers must fit both device limits, including for double-single pairs.
            max_buffer_elems: usize::try_from(
                limits
                    .max_buffer_size
                    .min(limits.max_storage_buffer_binding_size)
                    / element_bytes(Dtype::F64),
            )
            .unwrap_or(usize::MAX),
            unified_memory: software,
            deterministic: true,
            emulated_f64: true,
        };
        Ok(Self {
            info,
            adapter_type: ainfo.device_type,
            uid: next_uid(),
            device,
            queue,
            layout,
            pipeline_layout,
            cache: Mutex::default(),
            late_error,
        })
    }

    /// The double-single pipeline of `kernel`, built on first use.
    fn pair_pipeline(
        &self,
        kernel: &GpuKernel,
    ) -> Result<wgpu::ComputePipeline, DeviceError> {
        let mut slot = kernel
            .pair
            .lock()
            .map_err(|_| DeviceError::Backend("kernel cache poisoned".into()))?;
        if let Some(p) = slot.as_ref() {
            return Ok(p.clone());
        }
        let options = EmitOptions {
            target: Target::Wgsl,
            precision: Precision::DoubleSingle,
            workgroup_size: WORKGROUP,
            entry: "main".into(),
        };
        let source = ds::emit_wgsl_ds(&kernel.ir, &options)?;
        let scope = self.device.push_error_scope(wgpu::ErrorFilter::Validation);
        let module = self
            .device
            .create_shader_module(wgpu::ShaderModuleDescriptor {
                label: Some("rssn-ds"),
                source: wgpu::ShaderSource::Wgsl(source.into()),
            });
        let pipeline = self
            .device
            .create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some("rssn-ds"),
                layout: Some(&self.pipeline_layout),
                module: &module,
                entry_point: Some("main"),
                compilation_options: wgpu::PipelineCompilationOptions::default(),
                cache: None,
            });
        if let Some(e) = pollster::block_on(scope.pop()) {
            return Err(DeviceError::Backend(e.to_string()));
        }
        *slot = Some(pipeline.clone());
        drop(slot);
        Ok(pipeline)
    }

    fn prepare_dispatch(
        &self,
        kernel: &dyn CompiledKernel,
        rows: usize,
        lens: &[usize],
        params: &[f64],
        dtype: Dtype,
    ) -> Result<Dispatch, DeviceError> {
        let ir = kernel.ir();
        let k = kernel
            .as_any()
            .downcast_ref::<GpuKernel>()
            .ok_or_else(|| DeviceError::Mismatch("kernel compiled by another device".into()))?;
        let pipeline = match dtype {
            | Dtype::F32 => k.pipeline.clone(),
            | Dtype::F64 => self.pair_pipeline(k)?,
        };
        let rows32 = u32::try_from(rows)
            .map_err(|_| DeviceError::Unsupported("more than 2^32 rows".into()))?;
        let p = to_device(params, dtype);
        let pbuf = self.small(wgpu::BufferUsages::STORAGE, bytemuck::cast_slice(&p));
        let dims: [u32; 4] = [
            rows32,
            u32::try_from(ir.inputs).unwrap_or(u32::MAX),
            u32::try_from(ir.outputs.len()).unwrap_or(u32::MAX),
            0,
        ];
        let dbuf = self.small(wgpu::BufferUsages::UNIFORM, bytemuck::cast_slice(&dims));
        // `check_launch_cols` bounded every length by 2^31 - 1.
        let mut table: Vec<u32> = Vec::with_capacity(lens.len() * 2);
        let mut at = 0_u32;
        for &len in lens {
            let len = u32::try_from(len).unwrap_or(u32::MAX);
            table.extend([at, len]);
            at = at.saturating_add(len);
        }
        let cbuf = self.small(wgpu::BufferUsages::STORAGE, bytemuck::cast_slice(&table));
        let groups = rows32.div_ceil(WORKGROUP);
        let gx = groups.clamp(1, MAX_GROUPS_X);
        let gy = groups.div_ceil(gx).max(1);
        Ok(Dispatch {
            pipeline,
            params: pbuf,
            dims: dbuf,
            columns: cbuf,
            groups: [gx, gy],
        })
    }

    fn bind_dispatch(
        &self,
        dispatch: &Dispatch,
        input: &Buffer,
        output: &Buffer,
    ) -> Result<wgpu::BindGroup, DeviceError> {
        Ok(self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("rssn"),
            layout: &self.layout,
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: self.gpu_buffer(input)?.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: dispatch.params.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 2,
                    resource: self.gpu_buffer(output)?.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: dispatch.dims.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 4,
                    resource: dispatch.columns.as_entire_binding(),
                },
            ],
        }))
    }

    fn take_late_error(&self) -> Result<(), DeviceError> {
        let e = self.late_error.lock().ok().and_then(|mut s| s.take());
        e.map_or(Ok(()), |m| Err(DeviceError::Backend(m)))
    }

    fn gpu_buffer<'a>(
        &self,
        b: &'a Buffer,
    ) -> Result<&'a wgpu::Buffer, DeviceError> {
        if b.owner() != self.uid {
            return Err(DeviceError::Mismatch(
                "buffer belongs to another device".into(),
            ));
        }
        b.storage()
            .as_any()
            .downcast_ref::<GpuStorage>()
            .map(|s| &s.buffer)
            .ok_or_else(|| DeviceError::Mismatch("not a wgpu buffer".into()))
    }

    fn new_storage(
        &self,
        len: usize,
        dtype: Dtype,
    ) -> Buffer {
        let bytes = (len.max(1) as u64).saturating_mul(element_bytes(dtype));
        let buffer = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("rssn"),
            size: bytes,
            usage: wgpu::BufferUsages::STORAGE
                | wgpu::BufferUsages::COPY_SRC
                | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        Buffer::new(self.uid, dtype, len, Box::new(GpuStorage { buffer }))
    }

    fn small(
        &self,
        usage: wgpu::BufferUsages,
        bytes: &[u8],
    ) -> wgpu::Buffer {
        let size = (bytes.len().max(4) as u64).next_multiple_of(4);
        let buffer = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("rssn"),
            size,
            usage: usage | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        if !bytes.is_empty() {
            self.queue.write_buffer(&buffer, 0, bytes);
        }
        buffer
    }
}

#[allow(
    clippy::cast_possible_truncation,
    reason = "precision/range checked by caller invariants"
)]
fn to_f32(v: &[f64]) -> Vec<f32> {
    v.iter().map(|&x| x as f32).collect()
}

/// Bytes of one element: 4 for `F32`, 8 for a double-single pair.
const fn element_bytes(dtype: Dtype) -> u64 {
    match dtype {
        | Dtype::F32 => 4,
        | Dtype::F64 => 8,
    }
}

/// The host values in the layout of `dtype`: floats, or `(hi, lo)` pairs.
fn to_device(
    v: &[f64],
    dtype: Dtype,
) -> Vec<f32> {
    match dtype {
        | Dtype::F32 => to_f32(v),
        | Dtype::F64 => v.iter().flat_map(|&x| ds::split(x)).collect(),
    }
}

impl Device for WgpuDevice {
    fn info(&self) -> &DeviceInfo {
        &self.info
    }

    fn uid(&self) -> u64 {
        self.uid
    }

    fn alloc(
        &self,
        len: usize,
        dtype: Dtype,
    ) -> Result<Buffer, DeviceError> {
        Ok(self.new_storage(len, dtype))
    }

    fn upload(
        &self,
        host: &[f64],
        dtype: Dtype,
    ) -> Result<Buffer, DeviceError> {
        let b = self.alloc(host.len(), dtype)?;
        if !host.is_empty() {
            let data = to_device(host, dtype);
            self.queue
                .write_buffer(self.gpu_buffer(&b)?, 0, bytemuck::cast_slice(&data));
        }
        Ok(b)
    }

    fn download(
        &self,
        buffer: &Buffer,
        out: &mut [f64],
    ) -> Result<(), DeviceError> {
        let src = self.gpu_buffer(buffer)?;
        if buffer.len() != out.len() {
            return Err(DeviceError::Mismatch(format!(
                "buffer has {} elements, destination {}",
                buffer.len(),
                out.len()
            )));
        }
        if out.is_empty() {
            return Ok(());
        }
        let dtype = buffer.dtype();
        let bytes = (out.len() as u64) * element_bytes(dtype);
        let staging = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("rssn-readback"),
            size: bytes,
            usage: wgpu::BufferUsages::MAP_READ | wgpu::BufferUsages::COPY_DST,
            mapped_at_creation: false,
        });
        let mut enc = self
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor { label: None });
        enc.copy_buffer_to_buffer(src, 0, &staging, 0, bytes);
        self.queue.submit([enc.finish()]);
        let (tx, rx) = std::sync::mpsc::channel();
        staging.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = tx.send(r);
        });
        self.device
            .poll(wgpu::PollType::wait_indefinitely())
            .map_err(|e| DeviceError::Backend(format!("{e:?}")))?;
        rx.recv()
            .map_err(|e| DeviceError::Backend(e.to_string()))?
            .map_err(|e| DeviceError::Backend(e.to_string()))?;
        {
            let view = staging
                .slice(..)
                .get_mapped_range()
                .map_err(|e| DeviceError::Backend(format!("{e:?}")))?;
            let floats: &[f32] = bytemuck::cast_slice(&view);
            match dtype {
                | Dtype::F32 => {
                    for (o, &f) in out.iter_mut().zip(floats) {
                        *o = f64::from(f);
                    }
                },
                | Dtype::F64 => {
                    for (o, pair) in out.iter_mut().zip(floats.as_chunks::<2>().0) {
                        *o = ds::join(*pair);
                    }
                },
            }
            drop(view);
        }
        staging.unmap();
        self.take_late_error()
    }

    fn copy(
        &self,
        src: &Buffer,
        src_at: usize,
        dst: &mut Buffer,
        dst_at: usize,
        len: usize,
    ) -> Result<(), DeviceError> {
        super::check_copy(self.uid, src, src_at, dst, dst_at, len)?;
        if src.dtype() != dst.dtype() {
            return Err(DeviceError::Mismatch(
                "copy between buffers of different element types".into(),
            ));
        }
        if len == 0 {
            return Ok(());
        }
        let width = element_bytes(src.dtype());
        let mut enc = self
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor { label: None });
        enc.copy_buffer_to_buffer(
            self.gpu_buffer(src)?,
            src_at as u64 * width,
            self.gpu_buffer(dst)?,
            dst_at as u64 * width,
            len as u64 * width,
        );
        self.queue.submit([enc.finish()]);
        Ok(())
    }

    fn reduce(
        &self,
        op: super::ReduceOp,
        input: &Buffer,
    ) -> Result<f64, DeviceError> {
        super::array::reduce(self, op, input)
    }

    fn matmul(
        &self,
        a: &Buffer,
        b: &Buffer,
        c: &mut Buffer,
        m: usize,
        k: usize,
        n: usize,
    ) -> Result<(), DeviceError> {
        super::array::matmul(self, a, b, c, m, k, n)
    }

    fn compile(
        &self,
        ir: &KernelIr,
    ) -> Result<Arc<dyn CompiledKernel>, DeviceError> {
        let key = ir.structural_hash();
        let hit = {
            let mut cache = self
                .cache
                .lock()
                .map_err(|_| DeviceError::Backend("kernel cache poisoned".into()))?;
            let KernelLruCache {
                entries,
                order,
                next_tick,
            } = &mut *cache;
            let found = if let Some((k, tick)) = entries.get_mut(&key)
                && k.ir.same_program(ir)
            {
                *next_tick = next_tick.saturating_add(1);
                let stamp = *next_tick;
                *tick = stamp;
                let k = k.clone();
                order.push_back((key, stamp));
                if order.len() > MAX_CACHED_KERNELS.saturating_mul(2) {
                    order.retain(|(id, s)| entries.get(id).is_some_and(|(_, cur)| cur == s));
                }
                Some(k)
            } else {
                None
            };
            drop(cache);
            found
        };
        if let Some(k) = hit {
            return Ok(k);
        }
        let options = WgslOptions {
            workgroup_size: WORKGROUP,
            entry: "main".into(),
        };
        let source = emit_wgsl(ir, &options)?;
        let scope = self.device.push_error_scope(wgpu::ErrorFilter::Validation);
        let module = self
            .device
            .create_shader_module(wgpu::ShaderModuleDescriptor {
                label: Some("rssn"),
                source: wgpu::ShaderSource::Wgsl(source.into()),
            });
        let pipeline = self
            .device
            .create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some("rssn"),
                layout: Some(&self.pipeline_layout),
                module: &module,
                entry_point: Some("main"),
                compilation_options: wgpu::PipelineCompilationOptions::default(),
                cache: None,
            });
        if let Some(e) = pollster::block_on(scope.pop()) {
            return Err(DeviceError::Backend(e.to_string()));
        }
        let k = Arc::new(GpuKernel {
            ir: ir.clone(),
            pipeline,
            pair: Mutex::new(None),
        });
        let mut cache = self
            .cache
            .lock()
            .map_err(|_| DeviceError::Backend("kernel cache poisoned".into()))?;
        if !cache.entries.contains_key(&key) {
            while cache.entries.len() >= MAX_CACHED_KERNELS {
                let Some((victim, stamp)) = cache.order.pop_front() else {
                    break;
                };
                if cache
                    .entries
                    .get(&victim)
                    .is_some_and(|(_, cur)| *cur == stamp)
                {
                    cache.entries.remove(&victim);
                }
            }
        }
        cache.next_tick = cache.next_tick.saturating_add(1);
        let stamp = cache.next_tick;
        cache.entries.insert(key, (k.clone(), stamp));
        cache.order.push_back((key, stamp));
        if cache.order.len() > MAX_CACHED_KERNELS.saturating_mul(2) {
            let cache_ref = &mut *cache;
            let entries = &cache_ref.entries;
            cache_ref
                .order
                .retain(|(id, st)| entries.get(id).is_some_and(|(_, cur)| cur == st));
        }
        drop(cache);
        Ok(k)
    }

    fn launch(
        &self,
        kernel: &dyn CompiledKernel,
        rows: usize,
        input: &Buffer,
        params: &[f64],
        output: &mut Buffer,
    ) -> Result<(), DeviceError> {
        let lens = vec![rows; kernel.ir().inputs];
        self.launch_cols(kernel, rows, input, &lens, params, output)
    }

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
        check_launch_cols(self.uid, ir, rows, input, lens, output)?;
        if rows == 0 {
            return Ok(());
        }
        let dtype = input.dtype();
        if output.dtype() != dtype {
            return Err(DeviceError::Mismatch(
                "input and output buffers have different element types".into(),
            ));
        }
        let dispatch = self.prepare_dispatch(kernel, rows, lens, params, dtype)?;
        let bind = self.bind_dispatch(&dispatch, input, output)?;
        let mut encoder = self
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor::default());
        dispatch.encode(&mut encoder, &bind);
        self.queue.submit([encoder.finish()]);
        Ok(())
    }

    fn launch_repeated(
        &self,
        kernel: &dyn CompiledKernel,
        rows: usize,
        buffers: [&mut Buffer; 2],
        params: &[f64],
        steps: usize,
    ) -> Result<(), DeviceError> {
        let [a, b] = buffers;
        let ir = kernel.ir();
        let lens = vec![rows; ir.inputs];
        check_launch_cols(self.uid, ir, rows, a, &lens, b)?;
        check_launch_cols(self.uid, ir, rows, b, &lens, a)?;
        if a.dtype() != b.dtype() {
            return Err(DeviceError::Mismatch(
                "input and output buffers have different element types".into(),
            ));
        }
        if steps == 0 || rows == 0 {
            return Ok(());
        }
        let dispatch = self.prepare_dispatch(kernel, rows, &lens, params, a.dtype())?;
        if steps == 1 {
            let bind = self.bind_dispatch(&dispatch, a, b)?;
            let mut encoder = self
                .device
                .create_command_encoder(&wgpu::CommandEncoderDescriptor::default());
            dispatch.encode(&mut encoder, &bind);
            self.queue.submit([encoder.finish()]);
            return Ok(());
        }
        let binds = [
            self.bind_dispatch(&dispatch, a, b)?,
            self.bind_dispatch(&dispatch, b, a)?,
        ];
        for (submission, start) in (0..steps).step_by(DISPATCHES_PER_SUBMISSION).enumerate() {
            let count = (steps - start).min(DISPATCHES_PER_SUBMISSION);
            let mut encoder = self
                .device
                .create_command_encoder(&wgpu::CommandEncoderDescriptor::default());
            for step in start..start + count {
                // Each pass makes its writes visible to the next pass, which reads
                // the same buffer and writes into the other one.
                dispatch.encode(&mut encoder, &binds[step % 2]);
            }
            self.queue.submit([encoder.finish()]);
            if submission % MAX_QUEUED_SUBMISSIONS == MAX_QUEUED_SUBMISSIONS - 1 {
                self.synchronize()?;
            }
        }
        Ok(())
    }

    fn synchronize(&self) -> Result<(), DeviceError> {
        self.device
            .poll(wgpu::PollType::wait_indefinitely())
            .map_err(|e| DeviceError::Backend(format!("{e:?}")))?;
        self.take_late_error()
    }
}

#[cfg(test)]
mod tests {
    use super::DeviceType;
    use super::adapter_priority;

    #[test]
    fn vulkan_label_policy_preserves_validation_and_backend_selection() {
        for backends in [
            wgpu::Backends::PRIMARY,
            wgpu::Backends::all(),
            wgpu::Backends::GL,
        ] {
            let desc = super::instance_descriptor(backends);
            let mut expected = wgpu::InstanceFlags::default();
            if cfg!(target_os = "linux") && backends.contains(wgpu::Backends::VULKAN) {
                expected.insert(wgpu::InstanceFlags::DISCARD_HAL_LABELS);
            }
            assert_eq!(desc.backends, backends);
            assert_eq!(desc.flags, expected);
        }
    }

    #[test]
    fn adapter_priority_preserves_ordinals_and_order_within_a_class() {
        let mut usable = [
            (0, DeviceType::Cpu),
            (2, DeviceType::IntegratedGpu),
            (3, DeviceType::VirtualGpu),
            (4, DeviceType::IntegratedGpu),
            (5, DeviceType::DiscreteGpu),
            (7, DeviceType::Other),
            (8, DeviceType::Cpu),
        ];
        usable.sort_by_key(|&(_, kind)| adapter_priority(kind));
        assert_eq!(usable.map(|(ordinal, _)| ordinal), [5, 2, 4, 7, 3, 0, 8]);
    }
}
