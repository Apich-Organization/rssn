# RSSN 文档索引

[English](README.md) · [RSSN 快速开始](../README.zh-CN.md)

整体设计见[架构概览](../ARCHITECTURE.zh-CN.md)，功能与测试运行方式见 [README](../README.zh-CN.md)。下列每份指南完整覆盖一个主题，可运行示例位于[示例目录](../examples)。

| 文档 | 内容 |
|---|---|
| [构建、测试与发布](BUILDING.zh.md) | 工具链、Bazel 与 Cargo 目标、生成头文件、必需构建输入、发布与交叉编译、缓存、基准测试与分发渠道 |
| [执行后端、设备与加速](BACKENDS.zh.md) | 编译与执行：指令带、JIT、LIR、设备与缓冲区、GPU 源代码目标与精度、启动融合、仿真加速与新增设备 |
| [内核嵌入接口](KERNEL.zh.md) | 清单、签名、动态调用、宿主回调、插件、值、结构化结果与 C ABI |
| [作用域推理与可核查积分](SYMBOLIC_REASONING.zh.md) | 前提、类型化证明重放、条件重写、积分判定、收敛与测度换序 |
| [数值算子](NUMERICS.zh.md) | 数值算子的输入约定、回调驱动求解器，以及从线性代数到控制、统计与网格的各领域约定 |
| [量纲与单位](DIMENSIONS.zh.md) | 量纲代数、单位换算、仿射量、推导与嵌入 API |

另见[贡献流程](../CONTRIBUTING.zh-CN.md)、[变更日志](../CHANGELOG.zh-CN.md)、[安全报告](../SECURITY.zh-CN.md)、[语言绑定](../bindings/README.zh-CN.md)以及[编解码器生成器](../tools/rssn-api-gen/README.md)。
