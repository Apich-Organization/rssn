# 更新日志

[English](CHANGELOG.md)

本项目的主要变更记录在此，格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，版本号遵循[语义化版本规范](https://semver.org/lang/zh-CN/)。

## [未发布]

## [0.3.1] - 2026-12-13

### 证明与符号计算

- 统一判断检查器连接带槽等式图、命题图与证明 DAG。会话可验证作用域定理、分支合并、高阶见证、多项式符号与平方和证书。证明诊断保留缺失前提与来源。[推理指南](docs/SYMBOLIC_REASONING.zh.md)
- 应用可注册算子、谓词、蕴含关系与交换律。固定绑定和按名称调用均校验契约，编译后的标量路径验证 binary64 前提和返回值事实。[证明与注册示例](examples/automated_proving_and_interchange.rs)
- 公共表达式提取考虑共享子图和延迟分支。匹配器筛选重复变量、拆分大规模搜索，并区分搜索预算耗尽与结果数达到上限。绑定结构下的替换避免变量捕获。[归结与共享](docs/RESOLUTION_AND_CSE.zh.md)

### 微积分与代数

- 直接调用 F4 时可通过 `f4_basis_with_stats_in` 查看矩阵规模、临界对与消元次数，达到资源上限时也能查看已完成的工作。

- Risch–Trager–Bronstein 积分覆盖混合微分塔、有理与正切微分方程、代数曲线和部分特殊函数余项。Hermite 约化处理复有理函数重极点。支持的结果附可回放恒等式或障碍证书。[代数积分](docs/ALGEBRAIC_INTEGRATION.zh.md)
- 参数积分计入移动端点，Newton–Puiseux 展开支持局部积分。Gosper 和 Zeilberger 求和使用精确移位约化与规范化余式。Gruntz 极限跟踪消去和递归预算。[周期积分](docs/PERIODS.zh.md) · [局部展开](docs/LOCAL_EXPANSIONS.zh.md) · [求和](docs/GOSPER.zh.md)
- Fubini、Tonelli 与收敛性检查共享依赖边界、加权乘积、奇点和有限联合测度模型。混合偏导换序要求 `C2Binary`。[有限联合测度](docs/SYMBOLIC_REASONING.zh.md#检查换序与收敛)
- 多元分解使用仿射截面与模重组。Gröbner 证书、稀疏 FGLM 和 Wiedemann 约化扩展精确求解。CAD 遇到降次或多项式恒等消失时重建投影。复多项式求解器校验系数并拒绝超越函数输入。
- 整数分解结合近比值搜索、Pollard–Brent、ECM 与分块二次筛。丢番图求解支持更多未知数，并枚举带符号、有顺序的两平方和表示。

### 数值方法与模拟

- 时间步进、粒子更新和差分模板新增 AArch64 NEON 与 RISC-V V 路径。Linux RV64GC 的实数与复数向量核也会在运行时分派。直接使用 Cargo 构建时不再继承宿主 CPU。

- 新增认证复根簇、同伦路径与回路群验证，以及混合 Taylor 导数、隐式伴随与自适应张量列车交叉近似。[延拓](docs/HOMOTOPY_TUBES.zh.md) · [张量列车](docs/TT_CROSS.zh.md)
- 分块 Krylov 与 GCROT 跨求解复用子空间，Lanczos 为多个矩阵函数共享投影。Schur 和 Sylvester 内核改进降阶和并行执行。Krylov–Schur 将最终残差校验计入 `matvecs`。[Krylov 方法](docs/KRYLOV_RECYCLING.zh.md)
- 积分新增 hp 自适应、Smolyak 网格、可复用的 Filon–Legendre 方案，以及适用于驻点和耦合 Bessel 振子的 Levin 方法。时间积分新增并行外推和 Parareal。[数值方法](docs/NUMERICS.zh.md)
- `ode_series` 支持最高 60 阶。自适应 RK4 接受零绝对容差以便仅按相对误差控制。求解器校验回调宽度、奇异初值和非有限目标值。模拟请求拒绝未知字段及无效参数，DG Euler 默认启用限制器。
- `hyperpfq` 的两种形式统一使用带校验的延拓。复指数积分支持带符号阶数。修正分布端点、反常积分尾部、度量对称性、压力单位 barye 和物理常数的量纲传播。

### API 变更与迁移

- 清单覆盖 6,373 个算子，其中源代码声明 4,608 个、人工审查签名 1,179 个、回放见证 586 个。所有 `num_*` 算子必须有声明。见证采集采用确定性采样，拒绝不完整替换，失败时保留原表。
- `graph_canonical_form` 返回规范编号与邻接矩阵。需要输入排列时改用 `graph_canonical_labeling`。无向流按最终净流量计费。`madd` 和 `matmul` 至少需要两个操作数。拓扑、李代数和对称性算子的可选参数有显式重载。
- 符号 `mode` 在众数并列时返回 `None`，`primitive_root` 在单位群非循环时返回 `None`。值 ABI 以空的 `None` 变体表示缺失，数值描述统计内核仍取并列值中的最小值。

### 绑定与发布

- C ABI 及 Python、C++、Julia、R SDK 开放证明、多项式符号、换序、分支与注册接口。绑定保留精确张量元素、二进制字面量与后端错误。Python 按注册名查找算子，R 保留数组形状并拒绝 NUL 转义，Julia 通过 Artifacts 解析发布产物。
- Linux Vulkan 路径省略驱动调试标签以避免加载器崩溃，保留校验。SDK 检查 macOS 安装名并对齐部署目标。四种 SDK 共享 82 项一致性用例。发布流程支持从已有产物发布，并遵循试运行设置。
- 适配 Basin 4.1 的求解结果选择，升级 wgpu 31、Cranelift、bincode-next、Julia 和 CI 操作。Bazel 与 CI 通过 `//:attributions_check_test` 校验第三方许可声明。依赖变更后运行 `//:refresh_attributions`。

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

[未发布]: https://github.com/Apich-Organization/rssn/compare/v0.3.1...HEAD
[0.3.1]: https://github.com/Apich-Organization/rssn/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/Apich-Organization/rssn/compare/8b0ac97de9e15d446a38cddede3f50649d262564...v0.3.0
