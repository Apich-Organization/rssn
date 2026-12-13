# 执行后端、设备与加速

[English](BACKENDS.md) · [内核嵌入接口](KERNEL.zh.md) · [数值算子](NUMERICS.zh.md)

RSSN 将数值表达式的编译与批量内核执行分开。`Backend` 将表达式编译成可调用函数。`Device` 决定数据存放位置、计算精度和批量任务的执行设备。一行数据可以代表一个数据点、一个网格单元，或一条独立轨迹的初始状态。

## 后端

| 接口 | 实现与用途 |
|---|---|
| `backend::Backend` | `Interpreter` 始终可用。共享指令带通过 `TapeFunction` 实现 `Compiled` 与 `CompiledMulti`。`CraneliftBackend` 生成 CPU 机器码。`TieredBackend` 先在 CPU 上解释执行，在后台编译热点标量函数。 |
| `backend::device::Device` | `cpu` 与 `cpu-parallel` 在宿主运行。启用 `gpu-wgpu` 后，每个可用的 wgpu 适配器可注册为 `gpu:wgpu:N` 设备。 |
| `backend::device::DeviceBackend` | 连接两套接口。批量调用会上载输入、在设备上启动已编译程序，再下载输出。单点调用启动一个仅处理一行的内核。 |

`Backend::compile` 根据声明的输入生成标量 `Compiled` 函数；`compile_multi` 生成 `CompiledMulti` 程序，支持共享子表达式、批内保持不变的参数和多个输出。

`backend::current()` 依次选用当前线程最内层 `with_backend` 中的后端、进程默认后端，以及 `auto`。默认构建包含 `jit`、`gpu-wgpu` 与 `npy`。支持 Cranelift 的宿主在 `auto` 下采用 `tiered`，其他宿主使用 `interpreter`。标量调用保持 IEEE binary64 语义，即使机器上有 wgpu 适配器也是如此；GPU 支持只在请求时探测。默认分层在累计调用或批量行数达到 2,000 时开始编译机器码，编译失败时函数继续以解释模式执行。Rust 可通过 `--no-default-features` 自行选择编译特性。

`backend::named("cranelift")` 请求立即编译机器码。`backend::available()` 列出可用选项，包括 `cpu`、`cpu-parallel` 与 `gpu:wgpu:N` 这样的具体设备 ID；`gpu` 选择优先级最高且可用的 wgpu 适配器。显式选择设备时，无法执行的程序会返回编译错误，而 `DeviceBackend::new` 保留 CPU 指令带回退。`backend::select_default("auto")` 恢复自动选择，已经编译的程序继续使用原后端。

C 值 ABI 及其 C++、Python、Julia、R 封装共享同一套选择操作。`num_backend_current_name` 查询当前后端，无需创建句柄；`num_backend_named` 创建用于 `num_backend_compile` 或作用域编译的句柄；`num_backend_select_default` 设置 `num_backend_compile_current` 使用的进程默认后端，传入 `auto` 可恢复自动选择。

嵌入宿主可用 `backend::restrict_to_source` 控制源程序能否获取或使用 GPU 资源。仅允许 CPU 的作用域中，`auto` 与 CPU/JIT 选项仍可用，进程默认值由宿主控制。RSSN 的并行工作线程继承源程序权限和当前线程的后端覆盖。

NumPy 编解码器支持读入大端或小端、C 或 Fortran 布局的 float32 与 float64 数组，保留秩（含标量与空数组），写出采用小端 float64 与行主序。Rust 与 Aevia 使用 `rssn::io::npy` 的同一实现。C 值 ABI 使用 `num_npy_encode(shape, data)` 与 `num_npy_decode(hex)`，每次最多处理 262,144 个元素；字节以十六进制文本跨 ABI 传输，高级封装直接接收和返回字节。

### 分层执行与指令带

在机器码就绪前，`TieredBackend` 使用共享列式解释器处理内置指令批次。达到 32,768 行且当前 CPU 池有多个工作线程时，解释器把批次分成固定大小的块并行执行，含宿主回调的指令带保留逐行执行顺序。调用量达到编译阈值时，系统把编译工作提交给按需创建的后台线程池，线程数由 `execution::default_cpu_threads()` 决定，最多四个；机器码编译失败时该函数继续以解释模式执行。

Cranelift 在批次达到 64 行时把原生行循环的编译提交给同一后台池，编译期间继续使用已有的逐行入口。单输出且无宿主回调的批次达到 32,768 行时，也可在当前 CPU 池中并行运行原生代码。

表达式被降低为直线指令带，其中共享子表达式并折叠常量。指令带支持宿主算子调用、微分和区间求值。`KernelIr::from_tape` 转换可移植的算术、内建函数、比较、选择和索引选列操作，遇到持有宿主函数指针的 `Call`、`Extern1` 或 `Extern2` 时返回 `DeviceError::Unsupported`。若表达式已成功生成指令带，而内核转换或设备编译失败，由 `DeviceBackend::new` 创建的运行时会用 `TapeFunction` 在宿主执行。设备运行期间，`Compiled` 系列接口用 NaN 表示设备错误；需要处理具体错误时可直接调用 `Device` API。[指令带](../src/backend/tape.rs) · [内核转换](../src/backend/device/kernel.rs) · [设备适配](../src/backend/device/mod.rs)

`Tape::column_gather` 构建的指令带把偏移量放在第一个输入，其余输入为源列；`Tape::eval_columns` 每行读取一个选定的源列。带量纲的清单适配器为源和结果使用同一个正物理参考量。

## 设备、缓冲区与启动

`registry().list()` 描述运行时存在的设备。用 `get(id)` 显式选择，或用 `default_device()` 依次取优先级最高的可用 GPU、当前 Rayon 池有多个 worker 时的 `cpu-parallel`，以及 `cpu` 或第一个可用设备。wgpu 先注册可用的独立显卡，随后是集成、其他或未知、虚拟与软件适配器；同一类别内按 wgpu 的枚举顺序排列。每个 `gpu:wgpu:N` ID 使用该适配器原始的枚举序号，因此打开失败的设备会留下空缺，软件适配器在名称中标注。未发现可用 GPU 时，两个 CPU 设备仍然可用。清单的 `features.devices` 使用 `build_devices()` 描述编译进构建的能力，与适配器探测无关。[注册表](../src/backend/device/mod.rs) · [适配器探测](../src/backend/device/gpu.rs)

全局 Rayon 池探测可用 CPU，`RAYON_NUM_THREADS` 设置其规模，宿主也可围绕自身内核工作安装专用池。并行辅助函数使用当前活动池，在低于工作量阈值或只有一个 worker 时跳过分发。自带线程池的嵌入方可查询 `execution::default_cpu_threads()`，在不启动全局池的前提下沿用宿主默认值。[CPU 执行策略](../src/execution.rs)

`DeviceInfo` 描述设备类型、支持的 `Dtype` 与操作、并行度、缓冲区容量、统一内存与确定性。`ops.structured` 用于选择支持独立列长、按地址读取与折叠的程序；设备未实现的可选操作返回 `DeviceError::Unsupported`。`emulated_f64` 区分所声明 `F64` 的具体实现，`preferred_dtype` 在可用时选择 `F64`，否则选择 `F32`。

`Buffer` 属于某个设备实例。`upload` 把宿主 `f64` 切片转换为请求的设备类型，`download` 转换回宿主类型，`copy` 在同一设备同一类型的缓冲区之间搬移区间。默认复制经宿主中转，CPU 与 wgpu 设备使用各自的内存拷贝。外来缓冲区、复制类型不兼容以及非法形状都报告 `DeviceError::Mismatch`。

输入列拼接在同一个缓冲区中：等长输入列 `i` 起始于 `i * rows`，输出列 `k` 起始于 `k * rows`。`launch_cols` 中 `lens` 给出各输入列长度，其前缀和给出偏移，所有输出仍为 `rows` 个元素；`launch` 是等长形式，设备可以只实现它而不支持结构化启动。通用启动检查把 `rows` 与输入总量限制在 `2^31 - 1` 个元素以内，适配器限制可能更小。参数在每次启动时作为独立的宿主切片提供。[设备与缓冲区契约](../src/backend/device/mod.rs)

对于可移植指令带与等长宿主列，完整的传输与启动可用 `map_columns`。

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

重复启动时应保留已编译内核与缓冲区。输出按 `ir.outputs.len() * rows` 个元素分配，随后调用 `compile`、`upload`、`alloc` 与 `launch` 或 `launch_cols`，宿主需要结果时再 `download`。wgpu 上的提交可以是异步的，`download` 与 `synchronize` 等待工作完成，并可报告延迟出现的错误。[wgpu 设备](../src/backend/device/gpu.rs)

### 暂存、计划与缓存

已编译的 CPU 批次独占租用临时 `f64` 缓冲区。数值内核共享同一复用模块，用于类型化暂存与不可变计划：尺寸合适的空闲分配可被复用，对同一缓存计划的并发请求共享其构造，返回结果与活动租约仍归调用方所有。FFT 缓存按最近最少使用淘汰可用计划，带较大有界工作区的 FFT 计划有独立的两项缓存，大块复数暂存另有保留池。[暂存与计划 API](../src/kernels/reuse.rs)

`num_backend_call_batch_columns` 接收保留的标量程序、显式行数，以及按程序符号顺序排列的带量纲一阶张量输入，每个输入保留自身的物理量纲。执行器按已编译程序划分工作块，用当前 CPU 池处理独立块，在块之间检查取消，并以程序输出量纲返回一个有序张量。`num_backend_call_batch_par` 对 `[arity, rows]` 输入句柄使用相同的工作量估算与线程池；Rust 的 `call_batch_par` 对通用 `Compiled` 可调用对象使用固定行块。

`Tape::hessian` 在各分量间复用输入种子与指令带存储，内置指令较多的大型程序可在当前池上并行求值独立行；每个分量仍执行自己的超对偶运行，顺序遵循输出的声明变量顺序，不透明指令串行执行。`autodiff::jacobian` 在一次正向求值的基础上执行全部反向扫描，并并行计算独立行，行按表达式顺序、列按变量顺序排列。

CPU 设备按结构标识保留已校验的编译内核，重复请求复用其分析结果；对程序的相等性检查可防止结构哈希碰撞。

大型优化 `f64` 矩阵乘法把行主序切片直接交给 `faer` 并使用当前 Rayon 池，小规模乘法在调用线程执行。[优化稠密内核](../src/kernels/dense/optimized.rs)

## 内核中间表示与数组程序

`KernelIr` 在逐元素指令带之上增加整数索引寄存器、按地址读取列以及一个可选折叠。`Row`、`Rows`、`Len` 与整数运算作用于 `Ty::Idx`，数值类型为 `Ty::Num`，`ToIdx` 与 `ToNum` 在两者之间转换。`Load(col, idx)` 读取某一列的一个单元，`Gather` 为当前行选择一个输入列。`Fold` 用 `Inner` 重复其主体，并把值合并进 `Sum`、`Prod`、`Min` 或 `Max` 累加器，随后通过 `Acc` 读取。

`KernelIr::analyse` 校验操作数类型，并按数据依赖推导三个执行阶段：`Pre` 每行执行一次，包含循环不变工作与折叠次数；`Body` 按内层索引执行；`Post` 读取累计值。同时依赖内层索引与累加器的寄存器非法。`eval_row` 与 `eval_at` 提供宿主参考语义。[内核 IR 与校验](../src/backend/device/kernel.rs)

数组库通过同一启动接口表达常用算法。

| 计算 | 构造器 | 行与每行工作量 |
|---|---|---|
| 归约 | `reduce_pass` | 每个至多 256 元素的块一行，并在块内折叠 |
| 融合映射与归约 | `map_reduce_pass` | 折叠时逐元素求值映射并保存块部分和 |
| 行主序矩阵乘法 | `matmul_kernel` | 每个结果元素一行，并对其点积折叠 |
| CSR 矩阵向量乘 | `spmv_csr_kernel` | 每个矩阵行一行，并对其存储项折叠 |
| 一维与二维模板 | `stencil1d_kernel`、`stencil2d_kernel` | 每个网格点一行，使用固定读取与零、钳制或周期边界 |
| 全对相互作用 | `pairwise_kernel` | 每个物体一行，并对匹配伙伴折叠 |
| 自适应 ODE 轨迹组 | `dopri5_step` | 每条轨迹一行，用该行的时间与步长做一次内嵌步尝试 |

`array::run_cols` 在宿主列上运行结构化内核。`reduce` 与 `reduce_column` 逐层合并 256 路块并下载单个值；`map_reduce` 在一次启动中合并映射与首轮归约；`array::matmul` 用 `Device::copy` 把两个行主序操作数打包进同一输入缓冲区。wgpu 通过上述驱动实现其归约与矩阵乘法方法；CPU 设备专用的 `Device::reduce` 使用固定 4,096 元素分块并按序合并，与线程数无关。因此归约顺序与浮点行为可能因设备和入口而异。[数组内核与驱动](../src/backend/device/array.rs) · [CPU 归约](../src/backend/device/cpu.rs)

`ensemble_rk4` 执行固定步数的经典四阶 Runge–Kutta 推进；`rk4_step` 把四次右端项求值内联为每步一次启动，自治系统在多个步批次间复用绑定，含时右端项由宿主按索引计算每步时间而状态留在设备上。`ensemble_dopri5` 以自适应 Dormand–Prince 5(4) 向前积分，把每条轨迹的时间与步长保留在设备上；宿主在每批至多四次尝试后检查最小时间，最后一批也遵守启动预算。返回值包含尝试次数与最终状态列，超出预算的轨迹组报告 `DeviceError::Backend`。[定步驱动](../src/backend/device/mod.rs) · [自适应驱动](../src/backend/device/array.rs)

## CPU 执行与 LIR

顺序与并行 CPU 设备使用原生 `f64`。对逐元素内核，解释器以 128 行为块求值每条指令，把连续算术循环暴露给编译器向量化；超越函数使用标量数学运算，结构化内核使用参考求值器。并行设备用 Rayon 切分互不重叠的输出区间，逐元素解释器与原生路径的粒度为 2,048 行，结构化解释器为 128 行。它还可把足够宽的单行矩阵乘法切分为互不重叠的输出列区间，每个输出元素仍按原内层轴顺序累乘。

启用 `jit` 后，从 256 行起的 CPU 设备启动会尝试在首次使用时编译行循环并缓存结果；`Gather` 使用解释器，索引溢出等原生失败会以解释方式重跑该次启动。常规情形下原生与参考路径遵循相同的索引与数值约定；对含符号零的相等 `Min` 或 `Max` 折叠，二者可能选择不同的零符号。[CPU 执行](../src/backend/device/cpu.rs) · [原生降级](../src/backend/device/native.rs)

### JIT

* 算术、`sqrt`、`abs`、`floor`、`ceil`、比较、`select` 与整数幂是原生指令。
* `Inst::Gather` 是加载与索引指令：`inputs[base + offset]`，索引在计算地址前先被钳制，因此越界索引读到 NaN，绝不会访问缓冲区之外的内存。
* 算子通过 `OpDescriptor::jit(Lowering)` 声明编译方式：`Intrinsic`、`Extern1`、`Extern2` 或 `Gather`。未声明时由后端决定：标量求值器经适配层调用，其余在解释器中运行。
* 缓存键为 `mix(tape_structural_hash, manifest_hash ^ target_key())`，因此面向不同微架构、或算子语义不同的两次构建不会共享机器码。

### LIR

LIR 是供指令带批处理、CPU 内核与语言前端共用的 CPU 中间表示。它包含基本块、跳转、分支与模块内直接调用。`F64`、`I64`、`Bool` 与 `Slice` 类型的寄存器可变且零初始化，跳转并行地为目标块参数赋值。宿主切片具有带界的读写：越界读取产生 NaN，越界写入不生效。切片可跨越跳转与函数参数传递，函数结果为标量。校验会在进入接收只读切片的函数前追踪传递写入；大型模块在可用 CPU worker 上校验类型并分析局部切片别名，校验错误按函数顺序保留。已编译模块保留写入分析，供后续使用只读切片的调用复用。解释器在每次调用内复用参数缓冲区，并从有界暂存池租用大型寄存器帧的存储。

受检查的整数运算与浮点到整数转换可返回 `Outcome::Bailed`，`Term::Bail` 或超过 `MAX_CALL_DEPTH`（512）的模块调用同样如此；读取仍然有效时宿主可重跑该计算。`Module::interpret` 是参考实现，启用 `jit` 时 `lir_jit` 用 Cranelift 编译模块。[LIR](../src/backend/lir.rs) · [LIR 代码生成](../src/backend/lir_jit.rs)

前端省去 binary64 定义域检查时，可用 `Module::check_float_contracts` 独立验证指令处所需的取值类别。检查器沿可达分支传播事实，并验证模块内调用所使用的返回值类别。守卫之外的输入可继续走普通受检路径。[机器验证器](../src/backend/lir_domains.rs) · [重放测试](../tests/lir_domains.rs)

| 前端 | LIR 用法 |
|---|---|
| 指令带 | `lir::batch_from_tape` 把符合条件的指令放进列切片循环；Cranelift 批处理路径从 64 行起请求后台编译。 |
| `KernelIr` | `device::native::lower` 为 CPU 设备降低行循环、折叠与内核索引语义。 |
| Aevia Core IR | 符合条件的纯标量 `@jit` 函数使用 LIR 实现分支、受检查 `Int` 运算、递归与带燃料计数的自尾调用。 |

[后端计时示例](../examples/backend_timing.rs)在 100,000 行上比较参考执行、指令带按行与按列执行，以及两种 Cranelift 模式。用 `bazel run //:example -- --profile tools backend_timing` 在自有机器上测量各执行器。

## GPU 源代码目标与精度

`emit::emit(&KernelIr, &EmitOptions)` 为请求的目标生成源代码，各目标共享校验、阶段划分、折叠结构与越界检查约定。`wgsl::emit_wgsl` 是单精度 WGSL 的便捷入口。

| 目标 | 算术 | 集成方式 |
|---|---|---|
| WGSL | `f32` 或双单精度 | 经 `gpu-wgpu` 在 wgpu 上执行，含 naga 校验测试与依赖适配器的执行测试 |
| GLSL 4.50 compute | `f32` 或原生 `f64` 源码 | 源码导出与黄金测试 |
| OpenCL C 1.2 | `f32` 或原生 `f64` 源码 | 源码导出与黄金测试 |
| CUDA C++ | `f32` 或原生 `f64` 源码 | 源码导出与黄金测试 |
| Metal Shading Language | `f32` | 源码导出与黄金测试 |

后四种为外部运行时与编译器提供源码，其黄金测试比较生成的文本。WGSL 校验测试用 naga 解析并校验生成的模块，无需适配器。[生成器](../src/backend/device/emit.rs) · [生成器与设备测试](../src/backend/device/tests.rs)

生成器为每行分配一次调用。WGSL 与 GLSL 在 group 或 set 0 中按顺序使用五个绑定：输入、参数、输出、维度（`rows, inputs, outputs, pad`）与列元数据（`offset, length` 对）。Metal 使用对应的缓冲区索引。OpenCL 与 CUDA 以内核参数接收输入、参数、输出、列元数据、行数与输入列数。wgpu 用存储缓冲区承载参数、用 uniform 承载维度，按 64 行一组分发，第一轴超过 65,535 组时拆分为两维。

wgpu 设备按结构哈希缓存已编译内核，并在命中时校验原始 IR。已编译内核先使用单精度流水线，首次 `F64` 启动时构建其双单精度流水线。wgpu 上非空启动的输入与输出应使用同一元素类型；报告的 `max_buffer_elems` 以八字节元素保守计数。[wgpu 设备](../src/backend/device/gpu.rs)

### 双单精度算术

wgpu 上的 `Dtype::F64` 使用两个 `f32` 分量表示值 `hi + lo`。上载时拆分宿主值，下载时合并；着色器的输入、参数与输出都是八字节对数组。该表示携带约 48 个有效位，并保留 `f32` 的指数范围。`DeviceInfo::emulated_f64` 标记此表示，`dtype_epsilon` 为 `F32` 给出 `2^-23`、为原生 `F64` 给出 `2^-52`、为对表示给出 `2^-44`，自适应轨迹组据此设置端点余量。

对算术覆盖基本运算、比较、平方根、幂、舍入与初等函数，范围约简与级数或 Newton 修正均以对精度求值。依赖适配器的测试以绝对容差 `5e-12 * max(abs(reference), 1e-3)` 与 CPU 比较代表性初等函数结果。请把精度视为与工作负载和驱动相关：保持非零幅值与中间值大致在 `1e-30` 到 `1e30` 之间；三角范围约简会随自变量增大而损失绝对精度，`sin`、`cos` 与 `tan` 在 `|x| = 1e6` 之外返回 NaN。GPU 的 NaN 与无穷行为取决于具体实现。

对库用 `ds_hide` 隐藏中间舍入点，这一按位操作的零来自维度 uniform。当着色器优化器可能重结合或合并表达式时，它保留无误差变换所需的舍入，因此修改算术时应保留该屏障。

着色器上的内核索引寄存器使用有符号 32 位整数，以数值列承载的索引数据（如 CSR 行指针与列索引）也必须适配缓冲区的表示。`F32` 在 `2^24` 以上失去单位分辨率；双单精度表示允许更宽的确切整数范围，但仍受着色器索引转换与设备边界约束。[对算术](../src/backend/device/ds.rs) · [精度测试](../src/backend/device/tests.rs)

## 启动融合

`device::plan::Plan` 在等长外部列与先前内核输出之上构建图。用 `result` 标记期望的结果，调用 `fuse` 合并符合条件的启动，再在选定设备上调用 `run`。在 `y = f(x); z = g(y, w)` 这样的链条中，融合可以把中间列 `y` 替换为寄存器；被其他消费者需要或请求为最终结果的输出可继续作为合并内核的输出。

融合替换同一行的 `Input` 读取，重新编号参数与寄存器，并共享重复的输入源。生产者和消费者各含一个折叠、消费者使用 `Gather`，或对生产者列做按地址的 `Load` 或 `Len` 时，保持各自的启动边界。合并后的内核必须通过校验并保持执行顺序，较早的读取方会让生产者留在原槽位。等长工作负载下计划会处理启动之间的设备拷贝；输入列长不同时使用 `launch_cols`。[规划器与融合测试](../src/backend/device/plan.rs)

## 仿真加速

默认使用 CPU。Rust 可用 `backend::named("gpu")` 或 `gpu:wgpu:N` 选择设备，并在 `with_backend` 内调用现有求解器。嵌入运行的源程序需要宿主授予 GPU 能力。设备路径检查网格规模、边界类型、稳定条件和数值范围；规模较小或条件不符时使用 CPU，设备出错时从原始宿主状态重新求解。[设备选择](#设备缓冲区与启动)

| 现有入口 | GPU 驻留执行范围 |
|---|---|
| `physics_fdm` 的二维热扩散与二维、三维波动 | 固定边界。波动推进保留两个时间层。[源码](../src/sim/physics_fdm.rs) |
| `classical` 的旧版一维波动 | 初始帧保留输入边界值，后续帧应用齐次 Dirichlet 边界。[源码](../src/sim/classical.rs) |
| `fdm_nd` 的一至三维显式热扩散与迎风平流 | 支持符合条件的固定值、边界剖面和周期轴。返回轨迹的接口按请求读回帧。[源码](../src/sim/fdm_nd/explicit_device.rs) |
| `physics_fvm` 的一至三维 Burgers | 守恒 Lax–Friedrichs 通量，在单调 CFL 范围内支持周期轴和零梯度出流轴。[源码](../src/sim/physics_fvm/burgers_device.rs) |
| `dimensional` 的输运、波动和 `structured::wave_leapfrog` | 覆盖稳定的平流、扩散、平流扩散与黏性 Burgers。波动支持固定边界，结构网格波动还支持周期轴和镜面对称轴。使用宿主源项或边界回调时走 CPU。[输运与波动](../src/sim/dimensional/device.rs) · [结构网格波动](../src/sim/structured.rs) |
| 二维横磁 FDTD 和 `Yee::run` | `Ez/Hx/Hy` 模型保留阻尼带和软点源，通用 Yee 求解器加速一至三维无源周期真空。CPML、电导、色散与 TF/SF 走通用 CPU 求解器。[横磁 FDTD](../src/sim/models_fdtd_electrodynamics.rs) · [Yee FDTD](../src/sim/yee_fdtd.rs) |
| 通用 `ensemble_rk4` 与 `ensemble_dopri5` | 适用于右端项可表示为逐元素 `KernelIr` 的独立轨迹组，支持自治和含时方程。设备编译器无法解析 Rust 回调，回调由 CPU 求值。[常微分方程轨迹组](#内核中间表示与数组程序) |

设备求解只上传一次初始状态，使用两块可复用缓冲区保存推进中的场，包括多阶段之间的中间场。只求最终场时读回一次，保留轨迹时只读回请求的采样帧。使用固定内核与参数时，wgpu 复用缓冲区绑定，每次提交最多包含 32 个推进内核。wgpu 的 `F64` 使用双单精度算术。[驻留执行](../src/backend/device/field.rs) · [精度](#双单精度算术)

RSSN 在 x86-64 上选择 AVX2/FMA，在 AArch64 上选择 NEON。在 Linux RV64GC 上，若内核通过 ELF 硬件能力位报告 V，则选择 RVV 1.0。同一份二进制也能在没有 V 的 RV64GC 机器上运行。向量循环按 `vsetvli` 返回的实际长度推进，末尾不足一组时也一样。报告的两个 FP64 通道是调度下限，向量长度可变。实数与复数向量运算、时间积分和粒子更新共享该分派机制。不同架构的归约顺序与融合舍入可能不同。

CPU 对适用的差分模板按行做 SIMD，并在直接 N-body 中同时处理多个目标粒子，保留每个目标的源项求和顺序。声学 CPML 按连续面行更新；静电 PIC 在位置相同的相邻半步复用电场，省掉推进用不到的电势逆变换；分子动力学、SPH、分步演化与跳过程更新复用相应的 CPU 向量内核。稀疏与隐式求解、自适应收敛和 FFT 计算沿用各自的 CPU 算法。[热扩散模板](../src/kernels/simd/stencil.rs) · [粒子内核](../src/kernels/simd/particle.rs) · [PIC](../src/sim/pic.rs) · [声学](../src/sim/acoustics.rs)

接受宿主回调的 ODE 求解器对 Euler、RK4 与 Dormand–Prince 的阶段计算，以及辛积分的漂移和冲量更新复用 CPU 向量内核；函数回调与有序的自适应误差检查仍在宿主执行。零场 Ising 态密度枚举使用 Gray 码单自旋翻转并对各区块的能量精确计数，随机采样方法保留各自的随机数流和更新顺序。[时间推进内核](../src/kernels/simd/time_step.rs) · [辛积分](../src/sim/symplectic.rs) · [自旋模型](../src/sim/spin_models.rs)

高阶 Euler 在连续数据上扫描 CFL 步长约束，间断 Galerkin 在 SSPRK3 各阶段复用场存储，预处理三角有限元复用稀疏装配结构。自适应网格拓扑、树相互作用，以及绑定 CPU FFT 或宿主回调的流程需要专门的设备布局，目前由 CPU 执行。[Euler 求解器](../src/sim/euler_nd.rs) · [间断 Galerkin](../src/sim/dg.rs) · [三角有限元](../src/sim/fem_triangles.rs)

## 实现新设备

1. 在 `DeviceRegistry` 中登记唯一 ID，并通过 `DeviceInfo` 报告已实现的精度、操作与限制。内置的特性门控设备使用 `gpu:<api>:<ordinal>`，并通过 `build_devices()` 公布构建能力。无法初始化任何设备时，探测返回空列表。
2. 用 `Storage` 封装存储，用 `next_uid()` 标识设备实例。在传输与启动边界检查归属、形状与类型；设备能不经常规宿主传输搬移数据时重写 `copy`。
3. 校验并编译 `KernelIr`，目标匹配时复用源代码生成器。按结构哈希缓存，并在复用前校验 IR 相等。校验与后端失败通过 `DeviceError` 上报；异步运行时把延迟失败收集到 `download` 与 `synchronize`。
4. 实现并公布支持的启动与归约能力，用 `check_launch` 或 `check_launch_cols` 落实共享缓冲区契约。结构化设备可通过数组驱动实现归约与矩阵乘法。按声明的精度与参考实现比较数值结果，并测试外来缓冲区与错误尺寸。
5. 让源代码生成器测试不依赖硬件。黄金输出位于设备目录，可用 `RSSN_BLESS_GOLDEN=1` 重新生成。尽可能用目标编译器校验生成的代码，探测到合适适配器时运行执行测试。新增初等 `Intrinsic` 需要指令带与 CPU 语义，以及每个源代码目标的映射或辅助函数。
