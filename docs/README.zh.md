# RSSN 文档索引

[English](README.md) · [RSSN 快速开始](../README.zh-CN.md)

整体设计见[架构概览](../ARCHITECTURE.zh-CN.md)，功能与测试运行方式见 [README](../README.zh-CN.md)。下列每份指南完整覆盖一个主题，可运行示例位于[示例目录](../examples)。

| 文档 | 内容 |
|---|---|
| [参数积分的微分方程](PERIODS.zh.md) | Picard–Fuchs 算子、Gauss–Manin 系统、移动端点与精确归一化 Euler 级数 |
| [递归积分](RECURSIVE_INTEGRATION.zh.md) | 微分域塔、精确余项和初等可积性障碍的重放 |
| [Kummer 覆盖上的代数积分](ALGEBRAIC_INTEGRATION.zh.md) | 分歧极点、无穷远留数和实二次扭曲 |
| [多频 Filon 求积](FILON.zh.md) | 多个非均匀傅里叶频率共用分段振幅近似 |
| [块 Krylov 子空间回收](KRYLOV_RECYCLING.zh.md) | 多右端残差最小化、秩选择和跨线性系统子空间迁移 |
| [构建、测试与发布](BUILDING.zh.md) | 工具链、Bazel 与 Cargo 目标、生成头文件、必需构建输入、发布与交叉编译、缓存、基准测试与分发渠道 |
| [执行后端、设备与加速](BACKENDS.zh.md) | 编译与执行：指令带、JIT、LIR、设备与缓冲区、GPU 源代码目标与精度、启动融合、仿真加速与新增设备 |
| [内核嵌入接口](KERNEL.zh.md) | 清单、签名、动态调用、宿主回调、插件、值、结构化结果与 C ABI |
| [作用域推理与可核查积分](SYMBOLIC_REASONING.zh.md) | 前提、类型化证明重放、条件重写、积分判定、收敛与测度换序 |
| [搜索界与数值误差模型](ALGORITHM_BOUNDS.zh.md) | 多根 DAG 提取、精确线性证书、FGLM、残量 Wiedemann 和矩阵函数误差估计 |
| [作用域归结与算术子式共享](RESOLUTION_AND_CSE.zh.md) | 带极性的归结、精确算术冲突及共享和式与积式的关联图优化 |
| [超椭圆曲线的二次扭转](HYPERELLIPTIC_TWISTS.zh.md) | 留数谱、主除子倍数和实反正切坐标图 |
| [Gosper 精确求和](GOSPER.zh.md) | 整数移位轨道、带状反差分方程和独立核查的不可和证据 |
| [Schur 数值内核](SCHUR_KERNELS.zh.md) | 复 QR 消元、Krylov–Schur 残差和 Sylvester 波前回代 |
| [增量同余闭包](CONGRUENCE.zh.md) | 差分修复、证明分区与结合交换律匹配 |
| [多元因式分解](MULTIFACTOR.zh.md) | 仿射截线、模素数指示向量约束和精确因子重构 |
| [连续路径认证](HOMOTOPY_TUBES.zh.md) | 同伦路径证明、首次返回、单值置换与有向分块作用 |
| [自适应张量交叉插值](TT_CROSS.zh.md) | 嵌套骨架、采样验证与高维加权求和 |
| [数值算子](NUMERICS.zh.md) | 数值算子的输入约定、回调驱动求解器，以及从线性代数到控制、统计与网格的各领域约定 |
| [量纲与单位](DIMENSIONS.zh.md) | 量纲代数、单位换算、仿射量、推导与嵌入 API |

另见[贡献流程](../CONTRIBUTING.zh-CN.md)、[变更日志](../CHANGELOG.zh-CN.md)、[安全报告](../SECURITY.zh-CN.md)、[语言绑定](../bindings/README.zh-CN.md)以及[编解码器生成器](../tools/rssn-api-gen/README.md)。
