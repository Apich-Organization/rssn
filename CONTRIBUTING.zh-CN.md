# 参与 RSSN 开发

[English](CONTRIBUTING.md)

## 准备环境并运行定向测试

使用 Rust 1.100 或更高版本、Python 3.11 或更高版本，以及 Bazelisk。Bazelisk 会读取 `.bazelversion` 选择 Bazel 版本。以下命令均在仓库根目录运行。例如，运行保形插值的集成测试：

```console
cargo test --locked -p rssn --test interp_shape_preserving
```

修改数值算法时，请给出能够检出原问题的参考值、残差、守恒量或极限情形。优化性能时，请记录输入规模、构建配置、执行后端，以及在同一台机器上修改前后的耗时。

## 定位实现与检查项

| 改动 | 源码位置 | 对应的 CI 检查 |
|---|---|---|
| 重写规则、假设、单位 | `src/rules`、`src/graph`、`src/dim` | `bazel test //:rust_all_features_test //:contracts_test` |
| 数值方法、仿真、执行后端 | `src/kernels`、`src/sim`、`src/backend` | `bazel test //:rust_all_features_test`。涉及设备执行时，在有 wgpu 适配器的环境运行 `bazel test //:gpu_test`。 |
| 宿主算子、自动生成的契约 | `src/kernel`、`tools/rssn-api-gen` | `bazel test //:api_generator_test //:contracts_test` |
| C ABI 与跨语言绑定 | `src/ffi`、`bindings` | `bazel test //:headers_check_test //:ffi_native_clients_test //:bindings_check_test //:bindings_test` |
| 指南和可运行示例 | `docs`、`examples` | `bazel test //:docs_test` |

请保持已发布算子的名称和键稳定。使用生成器接入数值算子时，在 `tools/rssn-api-gen/codec-policy.tsv` 登记 Rust 函数路径和量纲策略。直接注册算子时，请提供量纲规则、签名或采用动态类型的原因，并填写清单中的算子说明。修改 C ABI 后，用 `bazel run //:refresh_headers` 重新生成头文件。[算子生成](tools/rssn-api-gen/README.zh-CN.md) · [宿主契约](docs/KERNEL.zh.md)

修改 Rust 代码后，运行 `bazel test //:fmt_test //:clippy_test`。构建指南列出了格式化工具链、各语言运行环境，以及适合磁盘受限机器的分批测试命令。[Bazel 指南](docs/BAZEL.zh.md) · [架构](ARCHITECTURE.zh-CN.md)

## 提交改动

每个拉取请求应聚焦一个问题，说明原有行为和改动后的结果，并列出实际运行的测试命令。需要保密的问题请通过[安全策略](SECURITY.zh-CN.md)中的渠道报告。

如需提交带有开发者来源证明（DCO）签署和加密签名的提交，请先阅读 DCO，并配置 Git 身份和签名密钥。暂存改动后运行 `git commit -s -S`。小写 `-s` 在提交说明中加入你的 `Signed-off-by` 行，大写 `-S` 使用已配置的密钥为提交签名。运行 `git log -1 --show-signature --format=full` 可同时查看两者。[DCO 1.1](https://developercertificate.org/) · [Git 提交选项](https://git-scm.com/docs/git-commit)
