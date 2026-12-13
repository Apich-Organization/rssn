# Execution backends, devices and acceleration

[简体中文](BACKENDS.zh.md) · [Embedding kernel](KERNEL.md) · [Numerical operators](NUMERICS.md)

RSSN separates compilation of a numeric expression from execution of a kernel
over a batch. A `Backend` turns a term into a callable function. A `Device`
places data, selects arithmetic precision and launches a program over rows. A row
can be a data point, a grid cell or the initial state of an independent
trajectory.

## Backends

| Interface | Implementations and uses |
|---|---|
| `backend::Backend` | `Interpreter` is always available. The shared tape implements `Compiled` and `CompiledMulti` through `TapeFunction`. `CraneliftBackend` compiles to CPU machine code. `TieredBackend` starts on the CPU tape and compiles hot scalar functions in the background. |
| `backend::device::Device` | `cpu` and `cpu-parallel` run on the host. With `gpu-wgpu`, each usable wgpu adapter registers a `gpu:wgpu:N` device. |
| `backend::device::DeviceBackend` | Connects the interfaces. A batch uploads its inputs, launches the compiled device program and downloads its outputs. A single-point call uses a one-row launch. |

`Backend::compile` produces a scalar `Compiled` function of its declared inputs;
`compile_multi` produces a `CompiledMulti` program with shared subexpressions,
parameters constant across a batch, and multiple outputs.

`backend::current()` uses the innermost thread-local `with_backend` scope, then a
process override, then `auto`. The default build includes `jit`, `gpu-wgpu` and
`npy`. `auto` chooses `tiered` on hosts supported by Cranelift and `interpreter`
elsewhere, keeps IEEE binary64 semantics for scalar calls — including on machines
with a wgpu adapter — and discovers GPU support only when it is requested.
Default tiering starts native compilation at 2,000 evaluations or batch rows, and
a failed compilation leaves the function on the CPU tape. Use
`--no-default-features` for Rust builds with explicit feature opt-ins.

`backend::named("cranelift")` requests immediate native compilation.
`backend::available()` lists canonical selectors, including `cpu`,
`cpu-parallel` and concrete `gpu:wgpu:N` IDs; `gpu` selects the preferred usable
wgpu adapter. A named device reports compilation errors when it cannot run a
program, while `DeviceBackend::new` keeps its tape fallback.
`backend::select_default("auto")` clears the process override; values already
compiled keep their backend.

The C value ABI and its C++, Python, Julia and R wrappers share these operations.
`num_backend_current_name` queries the active selector without creating a handle,
`num_backend_named` creates a handle for `num_backend_compile` or scoped
compilation, and `num_backend_select_default` sets the process default used by
`num_backend_compile_current`; pass `auto` to restore host selection.

Embedding hosts wrap source execution in `backend::restrict_to_source` to control
whether a program can acquire or use GPU resources. Under a CPU-only scope,
`auto` and the CPU/JIT selectors continue to work, and the process default stays
under host control. RSSN's parallel workers inherit the source grant and the
active thread-local backend override.

The portable NumPy codec reads float32 and float64 arrays with either byte order
and C or Fortran layout, preserving rank including scalars and empty arrays, and
writes row-major little-endian float64. Rust and Aevia use the same codec at
`rssn::io::npy`. The C value ABI uses `num_npy_encode(shape, data)` and
`num_npy_decode(hex)` with up to 262,144 values; octets cross that ABI as
hexadecimal text, and the high-level wrappers take and return ordinary bytes.

### Tiering and tape execution

`TieredBackend` uses the shared column interpreter for batches of built-in tape
instructions before native code is ready. From 32,768 rows it evaluates fixed
blocks on the active CPU pool when multiple workers are available, while tapes
with host callbacks keep their row-wise order. Reaching the compilation threshold
queues code generation in a lazily initialized pool of up to four workers sized
by `execution::default_cpu_threads()`; a function stays interpreted if that
compilation fails.

A Cranelift batch of at least 64 rows queues compilation of its native row loop
on the same pool and keeps the scalar entry while compilation runs. Single-output
batches without host callbacks also split native execution across the active pool
from 32,768 rows.

A term lowers to a straight-line tape with shared subexpressions and constant
folding. The tape supports host operator calls, differentiation and interval
evaluation. `KernelIr::from_tape` translates portable arithmetic, intrinsics,
comparisons, selection and indexed gathering, and returns
`DeviceError::Unsupported` for host function pointers in `Call`, `Extern1` and
`Extern2`. A term that lowers successfully can still run through `DeviceBackend`
when kernel translation or device compilation fails; the backend then uses
`TapeFunction`. During device execution the infallible `Compiled` interfaces
represent device errors as NaNs — use the explicit `Device` API for structured
errors. [Tape](../src/backend/tape.rs) · [Kernel translation](../src/backend/device/kernel.rs) · [Device adapter](../src/backend/device/mod.rs)

`Tape::column_gather` builds a tape with an offset in the first input and source
columns in the rest; `Tape::eval_columns` reads one selected source column per
row. The measured manifest adapter uses a common positive physical reference for
the sources and the result.

## Devices, buffers and launches

`registry().list()` describes devices present at run time. Use `get(id)` for an
explicit choice or `default_device()` for the preferred available GPU, then
`cpu-parallel` when the active Rayon pool has multiple workers, then `cpu` or the
first available device. wgpu registers usable discrete adapters first, followed
by integrated, other or unknown, virtual, and software adapters; adapters in one
class follow wgpu's enumeration order. Each `gpu:wgpu:N` ID uses that adapter's
original ordinal, so a failed open can leave a gap, and software adapters are
marked in their names. Both CPU devices remain available when discovery finds no
usable GPU. The manifest's `features.devices` uses `build_devices()` to describe
the capabilities compiled into a build, independently of adapter discovery.
[Registry](../src/backend/device/mod.rs) · [Adapter discovery](../src/backend/device/gpu.rs)

The global Rayon pool detects available CPUs; `RAYON_NUM_THREADS` sets its size
and a host can install a dedicated pool around its kernel work. Parallel helpers
use the active pool and skip dispatch below their work limits or with one worker.
Embedders with their own pools can query `execution::default_cpu_threads()` to
apply the host default without starting the global pool.
[CPU execution policy](../src/execution.rs)

`DeviceInfo` describes device kind, supported `Dtype` values and operations,
parallelism, buffer capacity, unified memory and determinism. Use
`ops.structured` for programs with independent column lengths, addressed reads
and a fold; optional operations report `DeviceError::Unsupported` when the device
has no implementation. `emulated_f64` distinguishes the implementation of the
advertised `F64`, and `preferred_dtype` chooses `F64` when available and `F32`
otherwise.

A `Buffer` belongs to one device instance. `upload` converts a host `f64` slice
to the device type, `download` converts it back, and `copy` moves a range between
buffers of the same device and type. The default copy stages through the host;
CPU and wgpu devices use their own memory copies. Foreign buffers, incompatible
types for a copy and invalid shapes report `DeviceError::Mismatch`.

Input columns are concatenated in one buffer: equal-length input column `i`
starts at `i * rows`, and output column `k` at `k * rows`. In `launch_cols`,
`lens` gives each input column's length and its prefix sum the offset, while all
outputs still have `rows` elements; `launch` is the equal-length form, and a
device may support it without structured launches. The common launch checks limit
`rows` and total input size to `2^31 - 1` elements, though adapter limits can
impose smaller buffers. Parameters are supplied as a separate host slice per
launch. [Device and buffer contracts](../src/backend/device/mod.rs)

For a portable tape and equal-length host columns, the complete transfer and
launch can use `map_columns`.

```rust
use rssn::backend::{device, tape::Tape};
use rssn::backend::device::{DeviceError, KernelIr};

fn evaluate(
    tape: &Tape,
    columns: &[&[f64]],
    params: &[f64],
) -> Result<Vec<Vec<f64>>, DeviceError> {
    let dev = device::registry()
        .get("cpu-parallel")
        .ok_or_else(|| DeviceError::Unsupported("cpu-parallel is unavailable".into()))?;
    let ir = KernelIr::from_tape(tape)?;
    device::map_columns(dev.as_ref(), &ir, columns, params)
}
# Ok::<(), Box<dyn std::error::Error>>(())
```

For repeated launches, retain the compiled kernel and buffers. Allocate the
output with `ir.outputs.len() * rows` elements, then call `compile`, `upload`,
`alloc` and `launch` or `launch_cols`, and `download` when host code needs the
result. On wgpu, submission can be asynchronous; `download` and `synchronize`
wait for work and can report deferred errors. [wgpu device](../src/backend/device/gpu.rs)

### Scratch, plans and caches

Compiled CPU batches lease exclusive temporary `f64` buffers. Numerical kernels
share the same reuse module for typed scratch and immutable plans: a sized
request can reuse an idle allocation that already fits, concurrent requests for
one cached plan share its construction, and returned results and active leases
stay owned by their callers. The FFT caches evict the least recently used
available plan, FFT plans with larger bounded workspaces keep their own two-entry
cache, and large complex scratch allocations have a separate retention pool.
[Scratch and plan APIs](../src/kernels/reuse.rs)

`num_backend_call_batch_columns` takes a retained scalar program, an explicit row
count and one measured rank-one tensor per input in the program's symbol order,
each retaining its own physical dimension. The executor sizes work blocks from
the compiled program, uses the active CPU pool for independent blocks, checks
cancellation between blocks and returns one ordered tensor in the program's
output dimension. `num_backend_call_batch_par` uses the same work estimate and
pool for `[arity, rows]` input handles, and the direct Rust `call_batch_par`
helper uses fixed row blocks for a generic `Compiled` callable.

`Tape::hessian` reuses input seeds and tape storage across entries, and large
programs with built-in instructions evaluate independent rows on the active pool;
each entry still uses its own hyper-dual run in the output's declared variable
order, and opaque instructions execute serially. `autodiff::jacobian` shares one
primal evaluation across the reverse sweeps and evaluates independent rows in
parallel, with rows in expression order and columns in variable order.

CPU devices retain validated compiled kernels by structural identity, so repeat
requests reuse the analysis; the equality check on the program protects against
structural hash collisions.

Large optimized `f64` matrix products pass row-major slices directly to `faer`
and use the active Rayon pool; small products run on the calling thread.
[Optimized dense kernels](../src/kernels/dense/optimized.rs)

## Kernel IR and array programs

`KernelIr` extends the elementwise tape with integer index registers, addressed
column reads and one optional fold. `Row`, `Rows`, `Len` and integer arithmetic
operate on `Ty::Idx`, numeric values have type `Ty::Num`, and `ToIdx`/`ToNum`
convert between them. `Load(col, idx)` reads a cell of one column and `Gather`
selects an input column for the current row. A `Fold` repeats its body using
`Inner` and combines values into `Sum`, `Prod`, `Min` or `Max` accumulators read
with `Acc`.

`KernelIr::analyse` validates operand types and derives three execution phases
from data dependencies: `Pre` runs once per row and includes loop-invariant work
and the fold count, `Body` runs per inner index, and `Post` reads accumulated
values. A register depending on both the inner index and an accumulator is
invalid. `eval_row` and `eval_at` provide the host reference semantics.
[Kernel IR and validation](../src/backend/device/kernel.rs)

The array library expresses common algorithms through the same launch interface.

| Computation | Builder | Rows and work per row |
|---|---|---|
| Reduction | `reduce_pass` | One row per block of up to 256 elements, with a fold over the block |
| Fused map and reduction | `map_reduce_pass` | The fold evaluates the map per element and stores block partials |
| Row-major matrix product | `matmul_kernel` | One row per result element, with a fold over its dot product |
| CSR matrix-vector product | `spmv_csr_kernel` | One row per matrix row, with a fold over stored entries |
| One- and two-dimensional stencil | `stencil1d_kernel`, `stencil2d_kernel` | One row per grid point, with fixed loads and zero, clamp or periodic boundaries |
| All-pairs interaction | `pairwise_kernel` | One row per body, with a fold over matching partners |
| Adaptive ODE ensemble | `dopri5_step` | One row per trajectory, with one embedded step attempt |

`array::run_cols` runs a structured kernel on host columns. `reduce` and
`reduce_column` combine 256-way blocks level by level and download a single
value; `map_reduce` combines the map and first reduction pass in one launch;
`array::matmul` packs two row-major operands into one input buffer with
`Device::copy`. wgpu implements its reduction and matrix-product methods through
these drivers, and the CPU device's dedicated `Device::reduce` uses fixed
4,096-element chunks combined in order, independent of thread count. Reduction
order and floating-point behavior can therefore differ across devices and entry
points. [Array kernels and drivers](../src/backend/device/array.rs) · [CPU reductions](../src/backend/device/cpu.rs)

`ensemble_rk4` runs a fixed number of classical fourth-order Runge–Kutta steps;
`rk4_step` inlines four right-hand-side evaluations into one launch per step,
autonomous systems reuse the same bindings across step batches, and for a
time-dependent right-hand side the host computes each step's time from its index
while state stays on the device. `ensemble_dopri5` integrates forward with
adaptive Dormand–Prince 5(4), keeping time and step size on the device for each
trajectory; the host checks the minimum time after each batch of up to four
attempts, respecting the launch budget even in the last batch. The result
includes the attempt count and final state columns, and an ensemble that exceeds
its budget reports `DeviceError::Backend`.
[Fixed-step driver](../src/backend/device/mod.rs) · [Adaptive driver](../src/backend/device/array.rs)

## CPU execution and LIR

The sequential and parallel CPU devices use native `f64`. For elementwise
kernels the interpreter evaluates each instruction over blocks of 128 rows,
exposing contiguous arithmetic loops to compiler vectorization; transcendental
functions use scalar math operations and structured kernels use the reference
evaluator. The parallel device splits disjoint output ranges with Rayon, with a
grain of 2,048 rows for the elementwise interpreter and native path and 128 rows
for the structured interpreter. It can also divide a sufficiently wide one-row
matrix product into disjoint output column ranges, with every output element
accumulating products in the original inner-axis order.

With `jit`, CPU device launches from 256 rows try to compile a row loop on first
use and cache it; `Gather` uses the interpreter, and a native bail such as index
overflow reruns the launch interpreted. Native and reference paths follow the
same index and numeric conventions in ordinary cases; an equal `Min` or `Max`
fold over signed zeros can choose a different zero sign.
[CPU execution](../src/backend/device/cpu.rs) · [Native lowering](../src/backend/device/native.rs)

### The JIT

* Arithmetic, `sqrt`, `abs`, `floor`, `ceil`, comparisons, `select` and integer
  powers are native instructions.
* `Inst::Gather` is the load/index instruction: `inputs[base + offset]`, with the
  index clamped before the address is computed, so an out-of-range index reads
  NaN and never memory outside the buffer.
* An operator declares how it compiles with `OpDescriptor::jit(Lowering)`:
  `Intrinsic`, `Extern1`, `Extern2` or `Gather`. Without a declaration the backend
  decides: a scalar evaluator is called through a shim, everything else runs in
  the interpreter.
* The cache key is `mix(tape_structural_hash, manifest_hash ^ target_key())`, so
  two builds for different micro-architectures, or with different operator
  semantics, never share machine code.

### LIR

LIR is a CPU intermediate representation shared by tape batching, CPU kernels and
language front ends. It has basic blocks, jumps, branches and direct
module-local calls. Registers of type `F64`, `I64`, `Bool` and `Slice` are mutable
and zero-initialized, and a jump assigns the target block parameters in parallel.
Host slices have bounded loads and stores: an out-of-range load produces NaN and
an out-of-range store has no effect. Slices can pass through jumps and function
arguments; function results are scalars. Validation traces transitive writes
before entering a function that receives a read-only slice, and large modules
verify types and analyse local slice aliases across available CPU workers,
keeping validation errors in function order. Compiled modules keep the write
analysis for later calls with read-only slices. The interpreter reuses argument
buffers within each call and leases storage for large register frames from a
bounded scratch pool.

Checked integer arithmetic and float-to-integer conversion can return
`Outcome::Bailed`, as can a `Term::Bail` or a module call exceeding
`MAX_CALL_DEPTH` (512); hosts can rerun a bailed computation while its reads stay
valid. `Module::interpret` is the reference implementation, and `lir_jit`
compiles modules with Cranelift when `jit` is enabled.
[LIR](../src/backend/lir.rs) · [LIR code generation](../src/backend/lir_jit.rs)

When a front end elides a binary64 domain check, `Module::check_float_contracts` can independently verify the required value classes at the instruction. It propagates facts through reachable branches and validates any return-class summaries used at module-local call sites. Front ends can retain an ordinary checked path for inputs outside a verified guard. [Machine verifier](../src/backend/lir_domains.rs) · [Replay tests](../tests/lir_domains.rs)

| Front end | LIR use |
|---|---|
| Tape | `lir::batch_from_tape` places eligible instructions in a loop over column slices; the Cranelift batch path requests background compilation from 64 rows. |
| `KernelIr` | `device::native::lower` lowers the row loop, fold and kernel index semantics for the CPU devices. |
| Aevia Core IR | Eligible pure scalar `@jit` functions use LIR for branches, checked `Int` arithmetic, recursion and self tail calls with fuel accounting. |

[Backend timing example](../examples/backend_timing.rs) compares reference, tape
row and column execution, and both Cranelift modes over 100,000 rows. Run it with
`bazel run //:example -- --profile tools backend_timing` to measure the executors
on your machine.

## GPU source targets and precision

`emit::emit(&KernelIr, &EmitOptions)` generates source for the requested target,
sharing validation, phase assignment, fold structure and bounds-checking
conventions across targets. `wgsl::emit_wgsl` is the single-precision WGSL
convenience entry point.

| Target | Arithmetic | Integration |
|---|---|---|
| WGSL | `f32` or double-single | wgpu execution with `gpu-wgpu`, naga validation tests and adapter-dependent execution tests |
| GLSL 4.50 compute | `f32` or native `f64` source | Source export and golden tests |
| OpenCL C 1.2 | `f32` or native `f64` source | Source export and golden tests |
| CUDA C++ | `f32` or native `f64` source | Source export and golden tests |
| Metal Shading Language | `f32` | Source export and golden tests |

The latter four supply source for an external runtime and compiler, and their
golden tests compare generated text. WGSL validation tests parse and validate
emitted modules with naga without requiring an adapter.
[Emitter](../src/backend/device/emit.rs) · [Emitter and device tests](../src/backend/device/tests.rs)

The generator assigns one invocation to each row. WGSL and GLSL use five bindings
in group or set 0 — input, parameters, output, dimensions (`rows, inputs,
outputs, pad`) and column metadata (`offset, length` pairs) — in that order. Metal
uses the corresponding buffer indices. OpenCL and CUDA take input, parameters,
output, column metadata, row count and input column count as kernel arguments.
wgpu uses storage buffers for parameters and a uniform for dimensions, dispatching
groups of 64 rows and splitting into two dimensions beyond 65,535 groups on the
first axis.

The wgpu device caches compiled kernels by structural hash and checks the original
IR on a hit. A compiled kernel starts with a single-precision pipeline and builds
its double-single pipeline on the first `F64` launch. On wgpu, use one element
type for the input and output of a nonempty launch, and note that the reported
`max_buffer_elems` is conservatively counted in eight-byte elements.
[wgpu device](../src/backend/device/gpu.rs)

### Double-single arithmetic

`Dtype::F64` on wgpu uses two `f32` components with value `hi + lo`. Upload splits
host values and download joins them; shader inputs, parameters and outputs are
arrays of eight-byte pairs. The format carries about 48 significant bits and keeps
the exponent range of `f32`. `DeviceInfo::emulated_f64` marks this representation,
and `dtype_epsilon` supplies `2^-23` for `F32`, `2^-52` for native `F64` and
`2^-44` for the pair implementation; the adaptive ensemble uses these values to
set its endpoint slack.

The pair arithmetic covers basic arithmetic, comparisons, square root, powers,
rounding and elementary functions, with range reduction and series or Newton
corrections evaluated in pair precision. Adapter-backed tests compare
representative elementary results with the CPU at absolute tolerance
`5e-12 * max(abs(reference), 1e-3)`. Treat the precision as workload- and
driver-dependent: keep nonzero magnitudes and intermediates within roughly
`1e-30` to `1e30`, expect trigonometric range reduction to lose absolute accuracy
as the argument grows, and note that `sin`, `cos` and `tan` return NaN beyond
`|x| = 1e6`. GPU NaN and infinity behavior is implementation-dependent.

The pair library hides intermediate rounding points with `ds_hide`, a bitwise
operation whose zero comes from the dimensions uniform. This preserves the
rounding required by error-free transformations when shader optimizers would
otherwise reassociate or contract expressions, so keep that barrier when changing
the arithmetic.

Kernel index registers on shaders use signed 32-bit integers, and index data
carried in numeric columns — CSR row pointers and column indices, for example —
must also fit the buffer's representation. `F32` loses unit resolution above
`2^24`; the double-single representation allows a wider exact integer range,
subject to the shader's index conversions and device bounds.
[Pair arithmetic](../src/backend/device/ds.rs) · [Precision tests](../src/backend/device/tests.rs)

## Launch fusion

`device::plan::Plan` constructs a graph over equal-length external columns and
outputs of earlier kernels. Mark the desired results with `result`, call `fuse` to
combine eligible launches, and call `run` on the chosen device. In a chain such as
`y = f(x); z = g(y, w)`, fusion can replace the intermediate column `y` with a
register; an output needed by another consumer or requested as a final result can
stay an output of the merged kernel.

Fusion substitutes same-row `Input` reads, renumbers parameters and registers and
shares repeated input sources. A producer and consumer with two folds, a consumer
that uses `Gather`, or an addressed `Load` or `Len` on the producer's column keeps
its launch boundary. The merged kernel must validate and preserve execution
order, and an earlier reader keeps the producer in its original slot. For
equal-length workloads the plan handles device copies between launches; use
`launch_cols` for programs with different input column lengths.
[Planner and fusion tests](../src/backend/device/plan.rs)

## Simulation acceleration

CPU is the default. In Rust, resolve `backend::named("gpu")` or a `gpu:wgpu:N`
selector and call the existing solver inside `with_backend`. Embedded source
programs need the GPU capability from their host. Device paths check the grid
size, supported boundaries, stability and the device's numerical range; small or
unsupported jobs use the CPU, and a device error restarts the solve from the
original host state. [Device selection](#devices-buffers-and-launches)

| Existing entry points | Resident GPU coverage |
|---|---|
| `physics_fdm` 2D heat and 2D/3D wave | Fixed faces. Wave updates alternate between two time levels. [Source](../src/sim/physics_fdm.rs) |
| `classical` legacy 1D wave | Captures the input faces in the initial snapshot and applies homogeneous Dirichlet boundaries to later frames. [Source](../src/sim/classical.rs) |
| `fdm_nd` explicit heat and upwind advection in 1D–3D | Eligible fixed values and profiles, and periodic axes. Solvers returning a history read back each requested frame. [Source](../src/sim/fdm_nd/explicit_device.rs) |
| `physics_fvm` Burgers in 1D–3D | Conservative Lax–Friedrichs fluxes with periodic and zero-gradient outflow axes in the monotone CFL range. [Source](../src/sim/physics_fvm/burgers_device.rs) |
| `dimensional` transport and wave, `structured::wave_leapfrog` | Stable advection, diffusion, advection–diffusion and viscous Burgers. Wave supports fixed faces and, in the structured solver, periodic and reflected axes. Host source and boundary callbacks use the CPU. [Transport and wave](../src/sim/dimensional/device.rs) · [Structured wave](../src/sim/structured.rs) |
| Transverse 2D FDTD and `Yee::run` | The `Ez/Hx/Hy` model retains its damping belt and soft point source. The general Yee solver accelerates periodic, source-free vacuum in 1D–3D. CPML, conductivity, dispersion and TF/SF use the general CPU solver. [Transverse FDTD](../src/sim/models_fdtd_electrodynamics.rs) · [Yee FDTD](../src/sim/yee_fdtd.rs) |
| Generic `ensemble_rk4` and `ensemble_dopri5` | Independent trajectories with an elementwise right-hand side expressed as `KernelIr`, autonomous or time-dependent. A Rust callback is evaluated on the CPU because its operations are opaque to the device compiler. [ODE ensembles](#kernel-ir-and-array-programs) |

Each device solve uploads its initial state once. Two reusable buffers keep the
evolving fields on the device, including intermediate fields in staged schemes. A
final-state solver reads back the final state, and a sampled solver reads back only
the requested frames. For a fixed kernel and fixed parameters, wgpu reuses buffer
bindings and submits up to 32 step dispatches together. GPU `F64` on wgpu uses
double-single arithmetic. [Resident execution](../src/backend/device/field.rs) · [Precision](#double-single-arithmetic)

RSSN selects AVX2/FMA on x86-64, NEON on AArch64 and RVV 1.0 on Linux
RV64GC when the kernel advertises V in the ELF hardware capabilities. A
single RV64GC binary also runs without V. Vector loops use the actual lane
count returned by `vsetvli`, including short tails. The reported two FP64
lanes are a scheduling minimum, not a fixed vector length. The same dispatch
covers real and complex vector operations, time integration and particle
updates. Reduction order and fused rounding can differ across architectures.

The CPU uses row-wise SIMD for applicable stencils and processes several target
particles at once in direct N-body, preserving each target's source summation
order. Acoustic CPML updates contiguous face rows, electrostatic PIC reuses the
electric field between matching kicks and skips the unused potential inverse
transform, and molecular dynamics, SPH, split-step evolution and jump-process
updates use the corresponding CPU vector kernels. Sparse and implicit solves,
adaptive convergence and FFT-based work keep their existing CPU algorithms.
[Heat stencil](../src/kernels/simd/stencil.rs) · [Particle kernels](../src/kernels/simd/particle.rs) · [PIC](../src/sim/pic.rs) · [Acoustics](../src/sim/acoustics.rs)

Host-callback ODE solvers share vector kernels for Euler, RK4 and
Dormand–Prince stage arithmetic and for symplectic drift and kick updates; their
callbacks and ordered adaptive error checks still run on the host. Zero-field
Ising density-of-states enumeration uses Gray-code single-spin updates and exact
per-block energy counts, while its stochastic samplers keep their own random
streams and update order. [Time-step kernels](../src/kernels/simd/time_step.rs) · [Symplectic solvers](../src/sim/symplectic.rs) · [Spin models](../src/sim/spin_models.rs)

High-order Euler uses contiguous CFL scans, discontinuous Galerkin reuses field
storage across SSPRK3 stages, and prepared triangular FEM reuses its sparse
assembly pattern. Adaptive mesh topology, tree interactions, and transforms
coupled to a CPU FFT or a host callback need their own device data layouts and
remain on the CPU. [Euler solver](../src/sim/euler_nd.rs) · [Discontinuous Galerkin](../src/sim/dg.rs) · [Triangular FEM](../src/sim/fem_triangles.rs)

## Implementing a device

1. Add a `DeviceRegistry` entry with a unique ID, and report implemented
   precision, operations and limits through `DeviceInfo`. Built-in feature-gated
   devices use `gpu:<api>:<ordinal>` and publish build capabilities through
   `build_devices()`. Discovery returns an empty list when no device can be
   initialized.
2. Wrap storage in `Storage` and use `next_uid()` to identify a device instance.
   Check owner, shape and type at the transfer and launch boundaries, and override
   `copy` when the device can move data without a host transfer.
3. Validate and compile `KernelIr`, reusing a source emitter where the target
   matches. Cache by structural hash and check IR equality before reuse. Surface
   validation and backend failures through `DeviceError`; for asynchronous
   runtimes, collect deferred failures in `download` and `synchronize`.
4. Implement and advertise the supported launch and reduction capabilities, and
   use `check_launch` or `check_launch_cols` to enforce the shared buffer
   contract. A structured device can implement reductions and matrix products
   through the array drivers. Compare numerical results with the reference at the
   declared precision, and test foreign buffers and wrong sizes.
5. Keep source-emitter tests independent of hardware. Golden outputs live in the
   device directory and can be regenerated with `RSSN_BLESS_GOLDEN=1`. Validate
   generated code with the target compiler where available, and run execution
   tests when discovery finds a suitable adapter. A new elementary `Intrinsic`
   needs tape and CPU semantics plus a mapping or helper per source target.
