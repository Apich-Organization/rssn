# 更新日志

[English](CHANGELOG.md)

本项目的主要变更记录在此，格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，版本号遵循[语义化版本规范](https://semver.org/lang/zh-CN/)。

## [未发布]

### 新增

- 符号会话可对支持的混合微分域塔返回已核查的原函数、精确余项和可重放的障碍。Trager 约化覆盖支持的绝对及相对代数曲线，注册恒等式可将部分余项扩展为特殊函数。[积分与推理指南](docs/SYMBOLIC_REASONING.zh.md)
- 作用域内的精确实数与解析前提进入独立检查器和等价图的条件重写。类型化高阶搜索具有明确预算，核查绑定及量词，并报告通过检查的等式所依赖的前提。
- Fubini、Tonelli 和收敛判定共用可核查的测度模型，覆盖依赖边界、加权和限制积、部分联合奇点及有限条件测度。[有限联合测度](docs/FINITE_JOINT_MEASURES.md)
- 算子契约同时用于固定重载与动态调用。独立检查器验证可执行 LIR 的 binary64 要求和返回事实，再允许数值专用化。

### 修复

- 优化器适配 Basin 4.0 的状态与投影梯度容差接口。优先报告已评估的选中迭代点，缺少选中记录时保留最终点。[优化器测试](tests/kernels/optimize.rs)

## [0.3.0]

### 新增

- 同一规则引擎负责化简、微积分、解方程与数值求值。量纲和单位校验覆盖符号表达式、结构化值与宿主回调。确定性内核清单描述实际参与分派的算子签名。
- 二次微分域上的 Abelian 约化可给出精确原函数证书，也可在定理适用时证明不存在初等原函数。测试使用 SymPy 独立验证属 5 和属 20 曲线的恒等式。创造性望远镜求和为超几何求和式推导递推关系及有理证书。[精确约化](tests/abelian_reduction.rs) · [创造性望远镜求和](examples/creative_telescoping.rs)
- 一维 Levin 求积可为多个振幅复用相位，二维自适应 Levin 求积支持矩形上的耦合相位。矩阵 Riemann–Hilbert 解使用柯西乘积积分处理靠近割线的求值。非扭结三次样条以线性时间和空间构造。[数值覆盖与限制](docs/NUMERICS.zh.md)
- 扩展后的内核覆盖精确与多精度算术、复分析、稠密与稀疏线性代数、优化、统计、控制及仿真。网格、分解结果和时间推进器可在多次求解之间复用。表格与科学文件 IO 支持 CSV、JSON、NumPy、Parquet、HDF5 和 netCDF。[可运行示例](examples/README.zh-CN.md)
- 新增恒定电磁场中的洛伦兹解析推进，支持零不变量的交叉场、按观察者时间推进位置与动量，以及对平滑变化场的中点采样。[带电粒子示例](examples/relativistic_particle.rs)
- 显式热扩散、输运、波动、FDTD 和通用 RK4、Dormand–Prince 轨迹组可将推进状态保留在选定的 GPU 上。CPU 内核加速差分模板、N-body、粒子更新和时间推进的阶段计算。零场 Ising 枚举通过 Gray 码更新精确统计能级。[仿真加速](docs/BACKENDS.zh.md#仿真加速)
- 独立符号请求在私有计算图中执行，并按输入顺序返回。CPU 内核共享 FFT 计划和临时存储。重复求值可用编译后的计算带、可选的 Cranelift JIT 或受支持的 wgpu 设备内核。[后端指南](docs/BACKENDS.zh.md)
- 四种语言的 SDK 共用 C 值 ABI，支持精确整数、带量纲值、张量形状、结构化结果以及宿主回调。批量接口逐项返回诊断。嵌入式指南说明句柄归属和内核清单的兼容性规则。[绑定指南](bindings/README.zh-CN.md) · [嵌入式指南](docs/KERNEL.zh.md)

### 变更

- Rust 调用方可迁移到 `rssn::api::Session` 进行符号计算，使用 `rssn::kernels` 直接调用数值算法。项归创建它的会话所有。请使用 0.3.0 附带的头文件和库重新构建原生客户端。[Rust 快速入门](README.zh-CN.md) · [C 与嵌入式指南](docs/KERNEL.zh.md)
- 源码构建需要 Rust 1.100 或更新版本。Cargo 默认生成 `rlib`，Bazel 构建并打包 C 库与 Python、Julia、R、C++ SDK。优化调用可迁移到基于 `basin` 的 `kernels::optimize`，用闭包提供目标函数，设置盒约束并读取显式停止原因。[构建指南](docs/BUILDING.zh.md) · [绑定指南](bindings/README.zh-CN.md)

### 移除

- 移除 0.2 系列按算子组织的 C FFI 入口。新的值和会话接口见[嵌入式指南](docs/KERNEL.zh.md)。

### 修复

- Rust 与 C++ 计算正确识别项所属的会话，避免复用另一会话中的同号节点。
- 修复 Abelian 多项式约化的最低次数边界，以及矩形 Levin 求积中可表示结果的提前上溢和下溢。
- 缩放统计量和复数标量算术的中间值，以保留更多极端输入下仍可表示的结果。带状 LU 改用连续存储，并检查消元结果是否有限。
- ETDRK4 直接计算复系数函数及其零点极限。零模受到恒定强迫时，结果恢复为对应的 Runge–Kutta 一步推进。[谱求解器](src/sim/spectral.rs)
- GPU 双单精度对数采用显式区间缩减和级数求值，修复 Intel Arc 上极小正数的精度偏差。[GPU 精度](docs/BACKENDS.zh.md#gpu-源代码目标与精度)
- Python 与 Julia 在原生调用中保留布尔值、宽整数、复数和张量形状，Julia 还保留有理数。[值接口约定](bindings/api/CONTRACT.zh-CN.md)

[未发布]: https://github.com/Apich-Organization/rssn/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/Apich-Organization/rssn/compare/8b0ac97de9e15d446a38cddede3f50649d262564...v0.3.0
