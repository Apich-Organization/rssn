# 仿真加速

[English](SIM_ACCELERATION.md)

默认使用 CPU。Rust 可用 `backend::named("gpu")` 或 `backend::named("gpu:wgpu:N")` 选择设备，并在 `with_backend` 内调用现有求解器。嵌入运行的源程序需要宿主授予 GPU 能力。设备路径检查网格规模、边界类型、稳定条件和数值范围。规模较小或条件不符时使用 CPU，设备出错时从原始宿主状态重新求解。[后端选择](BACKENDS.zh.md#设备选择与缓冲区)

| 现有入口 | GPU 驻留执行范围 |
| --- | --- |
| `physics_fdm` 的二维热扩散与二维、三维波动 | 固定边界。波动推进保留两个时间层。[源码](../src/sim/physics_fdm.rs) |
| `classical` 的旧版一维波动 | 初始帧保留输入边界值，后续帧应用齐次 Dirichlet 边界。[源码](../src/sim/classical.rs) |
| `fdm_nd` 的一至三维显式热扩散与迎风平流 | 支持符合条件的固定值、边界剖面和周期轴。返回轨迹的接口按请求读回帧。[源码](../src/sim/fdm_nd/explicit_device.rs) |
| `physics_fvm` 的一至三维 Burgers | 守恒 Lax–Friedrichs 通量，在单调 CFL 范围内支持周期轴和零梯度出流轴。[源码](../src/sim/physics_fvm/burgers_device.rs) |
| `dimensional` 的输运、波动和 `structured::wave_leapfrog` | 覆盖稳定的平流、扩散、平流扩散与黏性 Burgers。波动支持固定边界，结构网格波动还支持周期轴和镜面对称轴。使用宿主源项或边界回调时走 CPU。[输运与波动](../src/sim/dimensional/device.rs) · [结构网格波动](../src/sim/structured.rs) |
| 二维横磁 FDTD 和 `Yee::run` | `Ez/Hx/Hy` 模型保留阻尼带和软点源，通用 Yee 求解器加速一至三维无源周期真空。CPML、电导、色散与 TF/SF 走通用 CPU 求解器。[横磁 FDTD](../src/sim/models_fdtd_electrodynamics.rs) · [Yee FDTD](../src/sim/yee_fdtd.rs) |
| 通用 `ensemble_rk4` 和 `ensemble_dopri5` | 适用于右端项可表示为逐元素 `KernelIr` 的独立轨迹组，支持自治和含时方程。设备编译器无法解析 Rust 回调，回调由 CPU 求值。[常微分方程轨迹组](BACKENDS.zh.md#内核中间表示与数组程序) |

设备求解只上传一次初始状态，使用两块可复用缓冲区保存推进中的场，包括多阶段之间的中间场。只求最终场时读回一次，保留轨迹时只读回请求的采样帧。使用固定内核与参数时，wgpu 复用缓冲区绑定，每次提交最多包含 32 个推进内核。wgpu 的 `F64` 使用双单精度算术。[驻留执行](../src/backend/device/field.rs) · [精度和数值范围](BACKENDS.zh.md#gpu-源代码目标与精度)

CPU 对适用的差分模板按行做 SIMD，并在直接 N-body 中同时处理多个目标粒子，保留每个目标的源项求和顺序。声学 CPML 按连续面行更新。静电 PIC 在位置相同的相邻半步复用电场，省掉推进用不到的电势逆变换。分子动力学、SPH、分步演化与跳过程更新复用相应的 CPU 向量内核。稀疏与隐式求解、自适应收敛和 FFT 计算沿用各自的 CPU 算法。[热扩散模板](../src/kernels/simd/stencil.rs) · [粒子内核](../src/kernels/simd/particle.rs) · [PIC](../src/sim/pic.rs) · [声学](../src/sim/acoustics.rs)

接受宿主回调的 ODE 求解器对 Euler、RK4 和 Dormand–Prince 的阶段计算，以及辛积分的漂移和冲量更新复用 CPU 向量内核。函数回调和有序的自适应误差检查仍在宿主执行。零场 Ising 态密度枚举使用 Gray 码单自旋翻转并对各区块的能量精确计数。随机采样方法保留各自的随机数流和更新顺序。[时间推进内核](../src/kernels/simd/time_step.rs) · [辛积分](../src/sim/symplectic.rs) · [自旋模型](../src/sim/spin_models.rs)

高阶 Euler 在连续数据上扫描 CFL 步长约束，间断 Galerkin 在 SSPRK3 各阶段复用场存储，预处理三角有限元复用稀疏装配结构。自适应网格拓扑、树相互作用，以及绑定 CPU FFT 或宿主回调的流程需要专门的设备布局，目前由 CPU 执行。[Euler 求解器](../src/sim/euler_nd.rs) · [间断 Galerkin](../src/sim/dg.rs) · [三角有限元](../src/sim/fem_triangles.rs)
