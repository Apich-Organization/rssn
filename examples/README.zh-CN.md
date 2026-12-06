# RSSN 示例

[English](README.md) | [简体中文](README.zh-CN.md)

在仓库根目录运行 `bazel run //:example -- NAME` 执行 Rust 示例。

| 示例 | 内容 |
|---|---|
| [quickstart](quickstart.rs) | 会话、符号与数值目标 |
| [symbolic_calculus](symbolic_calculus.rs)、[solve_equations](solve_equations.rs) | 重写、微积分与方程求解 |
| [automated_proving_and_interchange](automated_proving_and_interchange.rs) | 默认 CERG–TPK 融合、PolySign SOS/CAD 证明、分支细化与可核查算子交换 |
| [creative_telescoping](creative_telescoping.rs) | 推导 Franel 数的二阶递推关系，并用精确求和核对 19 项 |
| [units_and_dimensions](units_and_dimensions.rs) | 物理单位与量纲检查 |
| [linear_algebra](linear_algebra.rs)、[numeric_kernels](numeric_kernels.rs) | 矩阵分解、数值求解与实数 FFT 重建 |
| [ode_pde](ode_pde.rs)、[simulation_field](simulation_field.rs) | 演化模型与场 |
| [simulation](simulation.rs)、[scenario_catalog](scenario_catalog.rs) | 按名称调度仿真与查看场景类型元数据 |
| [relativistic_particle](relativistic_particle.rs) | 恢复零不变量交叉电磁场中带电粒子的位置与动量 |
| [compile_expression](compile_expression.rs) | 可复用的编译求值 |
| [weighted_calibration](weighted_calibration.rs) | 加权分位数与阈值置信度 |
| [engine_timing](engine_timing.rs)、[backend_timing](backend_timing.rs) | 符号负载与 CPU 后端计时 |
| [io_formats](io_formats.rs) | HDF5（分块/过滤/变长/软链接）、Parquet（Brotli/Bloom/PageIndex）、VTK、WAV、PNG、GIF 与 CSV |
| [sim_postprocess_vis](sim_postprocess_vis.rs) | 2D 仿真结果后处理导出为 HDF5、VTK、PNG、SVG、GIF 与 WAV |
| [timeseries_and_control](timeseries_and_control.rs) | 时间序列滤波、频谱分析与控制系统设计 |
| [C 冒烟示例](c/smoke.c) | C ABI 会话句柄与所有权管理 |
| [C 后端选择](c/backend_selection.c) | 通过 C ABI 查询和选择执行后端 |
| [C NPY 编解码](c/npy_codec.c) | 通过 C ABI 编解码 `.npy` 负载 |
| [C 算子契约](c/operator_contract.c) | 在 C 中检查算子清单条目与签名 |

计时示例需使用 `tools` 配置，后端对比还需启用 `jit`：

```sh
bazel run //:example -- --profile tools engine_timing
bazel run //:example -- --profile tools backend_timing
```

特性与 C 工具链详见[构建指南](../docs/BUILDING.zh.md)。
