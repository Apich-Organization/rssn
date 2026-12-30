# 构建、测试与发布 RSSN

[English](BUILDING.md)

Bazel 是参考构建系统：它产出 Rust 库、C 产物、生成的头文件与发布归档，并运行测试、绑定与生成器流程。日常开发仍可使用 Cargo。两者读取同一份 `Cargo.lock`。

## 工具链

使用经 Bazelisk 安装的 Bazel 7.7.1、Python 3.11 或更高版本，以及 `Cargo.toml` 指定的 Rust 工具链。若 Bazelisk 以 `bazelisk` 名称安装且没有 `bazel` 别名，请将下文命令中的 `bazel` 换成 `bazelisk`。Windows 上应将 Bazel 输出根目录放在 NTFS 卷上，例如 `bazelisk --output_user_root=D:/bz build //:headers`。

头文件与绑定的重新生成及其检查使用 clang-format 23.1.5。若它不在 `PATH` 中，设置 `CLANG_FORMAT` 或传入 `--repo_env=CLANG_FORMAT=/path/to/clang-format`。RSSN 模块同时向 Aevia 导出源码、工作流规则和 LLVM pass。

## 使用 Cargo 构建浏览器应用

对于目标为 `wasm32-unknown-unknown` 的单线程浏览器应用，请在应用的清单中禁用默认功能并选择 JavaScript 随机数后端。此示例假定 RSSN 源码位于同级目录。

```toml
[dependencies]
rssn = { path = "../rssn", default-features = false }

[target.'cfg(all(target_arch = "wasm32", target_os = "unknown"))'.dependencies]
getrandom = { version = "0.4", features = ["wasm_js"] }
```

安装目标后，在应用目录运行 `cargo build --target wasm32-unknown-unknown`。Zstandard 依赖需要支持 Wasm 的 C 编译器和归档工具，例如 Clang 和 llvm-ar。使用 wasm-bindgen 生成浏览器所需的 JavaScript 绑定。

RSSN 仅在非 Wasm 目标上启用 faer 的 Rayon 后端。Wasm 上的优化稠密矩阵乘法采用串行计算。Cargo 会合并功能，因此其他依赖如果启用了 `faer/rayon`，仍可能引入 `atomic-wait`。符号调度器和时间预算通过 `web-time` 使用浏览器的单调时钟。宿主环境必须提供 `performance.now()`。此配置不涵盖 JIT、GPU 或原生插件。

## 构建目标

| 命令 | 产物或检查 |
|---|---|
| `bazel build //:rustlib` | 供下游 crate 使用的开发版 Rust 库 |
| `bazel run //:check` | 全工作区类型检查，不链接测试二进制 |
| `bazel build //:manifest` | `bazel-bin/manifest/` 下的内核清单 JSON |
| `bazel build //:headers` | `bazel-bin/headers/` 下的 C 与 C++ 头文件 |
| `bazel build //:ffi_distribution` | 一次 rustc 调用产出静态与动态 C 库 |
| `bazel build //:ffi_dev` | 供绑定开发使用的全特性 cdylib |
| `bazel run //:example -- quickstart` | 运行 Rust 示例，可附加 `--profile` |

| 测试目标 | 覆盖范围 |
|---|---|
| `//:test` | 默认 Rust 测试套件与生成契约 |
| `//:rust_minimal_test` | 关闭默认特性的 Rust 测试 |
| `//:rust_all_features_test` | 全特性 Rust 测试，含本机可运行的 GPU 测试 |
| `//:integration_test` | 特性、契约、头文件、见证重放与四种语言绑定 |
| `//:rust_ignored_test //:witness_test` | 长时间数值回归与版本控制签名的重放 |
| `//:clippy_test` / `//:fmt_test` | 严格 Clippy 与 nightly rustfmt |
| `//:rustdoc_test` | 核查双语指南、本地文件链接和预印本算例，构建全特性 Rust API 文档并严格检查链接 |
| `//:docs_test` | 完成上述检查，再运行 Rust 示例和 `rssn` 包的文档测试 |
| `//:abelian_certificates_test` | Abelian 约化测试，并用 SymPy 1.14 独立验证证书 |
| `//:ffi_native_clients_test` | 原生 C 与 C++ 客户端，Linux 静态链接，其余平台动态链接 |
| `//:bindings_check_test //:bindings_test` | 生成绑定与 Python、Julia、R、C++ 测试套件 |
| `//:generated_sources_check_test` | 生成的契约、结构化规则、绑定与编解码器 |
| `//:api_generator_test` | 源模型与生成器，不链接 RSSN |
| `//:headers_check_test` | 生成的 C 与 C++ 头文件 |

CI 以 `--test_arg=--batches=4` 运行默认、最小与全特性套件，以限制同时存在的测试二进制。磁盘空间紧张的机器可用 `--define=rssn_bounded_tests=1`，让 `//:rust_all_features_test` 每次运行两个集成测试并在每组后回收可执行文件。Abelian 证书测试需要 `--repo_env=PYTHON=/absolute/path/to/python` 指定其 SymPy 环境。

绑定集成测试需要带 NumPy 的 Python、Julia、带开发头文件的 R，以及带 C++ 编译器的 CMake。它把 R 包安装到构建状态中，并向各套件传入同一个显式库文件。加 `--config=release` 可测试优化后的 cdylib。若 R 使用独立的 C++ 工具链，用 `--repo_env=CXX=/path/to/c++` 选择与之兼容的编译器。

| 重新生成目标 | 作用 |
|---|---|
| `bazel run //:refresh_headers` | 不编译 libRSSN 即重写 `rssn.h` 与 `rssn.hpp` |
| `bazel run //:refresh_contracts` | 刷新原生契约、绑定与编解码器 |
| `bazel run //:refresh_bindings` | 用最新清单刷新语言门面 |
| `bazel run //:refresh_bindings_from_manifest -- --manifest manifest.json` | 从已链接的构建刷新门面 |
| `bazel run //:refresh_witness` | 采集新测试轨迹并挖掘 `signatures.witnessed.json` |

## 第三方许可清单

修改依赖、`Cargo.lock`、`about.toml` 或 `about.hbs` 后，在仓库根目录重新生成
`ATTRIBUTIONS.md` 并核对差异。

```sh
cargo install --locked cargo-about@0.9.3
cargo fetch --locked
bazel run //:refresh_attributions
bazel test //:attributions_check_test
```

CI 在 `//:test` 之外单独执行此项检查。检查使用 `cargo about generate --frozen`
在临时目录重新生成清单，入库文件缺失或过期都会报错。

## Rust 与 C 产物

`bazel build //:rustlib` 构建供下游 crate 使用的 `rlib`；`cargo check` 生成用于类型检查的 Rust 元数据。准备 C 产物时需显式构建 C 静态库与动态库：

```sh
bazel run //:refresh_headers
bazel build //:ffi_distribution
cc -I. examples/c/smoke.c bazel-bin/ffi_distribution/ffi/librssn.a -lm -lpthread -ldl -o smoke
./smoke
```

默认 FFI 分发包含 Cranelift JIT、NumPy `.npy` I/O 与 wgpu。它使用通用目标 CPU 与展开语义，使受保护的 C 入口能返回 `RssnStatus::Panic`。FFT 规划仍可在运行时选择 CPU 指令。C 链接参数因平台而异。

直接用 Cargo 构建时采用 Rust 目标平台的默认基线，交叉编译不会继承构建机的 CPU 设置。仅在本机运行基准测试时可设置 `RUSTFLAGS="-C target-cpu=native"`。常规构建脚本只依赖 Rust 标准库。生成头文件需要可选的 `dev-headers` 特性以及 `DEV=1`，从而把 cbindgen 及其依赖排除在普通 Rust 构建之外。只设 `DEV=1` 而不启用该特性会报错，避免把过期头文件当成生成成功。

## 必需的构建输入

两张版本控制的表属于构建输入，而非库的生成产物：

* `signatures.overlay.json` 声明比规则集更强的契约，会原样复制到构建输出。Git 检出、源码归档与 Cargo 包都必须包含它。
* `signatures.witnessed.json` 保存从测试语料挖掘出的签名（见[内核嵌入接口](KERNEL.zh.md#见证签名)）。用 `bazel run //:refresh_witness` 重新生成。

缺少任一文件都会导致构建失败，并在消息中指明该文件，因此同一份源码的两次构建不会产生不同清单。签名无效会在清单构造阶段失败，而不会悄悄改变类型化 API。本地签名修改属于源码修改，应与使用它的代码一并提交。没有见证的算子保留其声明、推导或 overlay 签名。

构建元数据遵循 `SOURCE_DATE_EPOCH`、`VERGEN_IDEMPOTENT` 与显式 `VERGEN_*` 覆盖。Linux 上从 `/etc/os-release`、`/proc` 与 `uname` 读取宿主信息；缺少这些设施或缺少 Git 的平台与源码归档报告 `unknown`。CPU 数取 Rust 的可用并行度，可能反映容器配额。需要可复现的元数据时，设置 `VERGEN_IDEMPOTENT=1` 与 `SOURCE_DATE_EPOCH`，并为期望的归档来源提供显式 `VERGEN_*` 值。

## 发布构建

`bazel run //:package_ffi` 或 `bash scripts/build_ffi.sh --package` 生成归档；Windows 上使用 `scripts/build_ffi.ps1 -Package`。归档包含库、生成头文件、示例与双语指南，并附带 SHA-256 文件。开发阶段可用 `bazel run //:package_ffi_dev -- --dist-dir dist` 打包 `//:ffi_distribution_dev`，归档名带 `-dev` 后缀。

发布版启用全部特性、fat LTO 与 LLVM 优化器，因此需先配置与宿主匹配的 LLVM SDK。`bazel run --config=release-max //:release_ffi` 打包原生 SDK 与四种语言绑定，并在发布前运行打包后的客户端测试；`--llvm-overlay` 与 `-LlvmOverlay` 包装参数保留 `-llvm` 归档后缀。`//:release_pass_gate` 在构建两个库之前运行 LLVM 探针。`//:package_ffi_from_binaries` 接受 `--native-dir` 与 `--headers-dir`，对一组已有的匹配产物执行同样的校验。`bazel run //:ffi_package_smoke -- --archive /path/to/rssn.tar.gz` 检查已有归档。

`--config=release` 使用 ThinLTO 与 16 个代码生成单元；`--config=release-local` 关闭 LTO 并保留 O3，优化器仍然启用；`--config=release-max` 使用 fat LTO 与单个代码生成单元。`--define=rssn_lto` 与 `--define=rssn_codegen_units` 可为受控实验覆盖上述设置。这些配置作用于链接产物，与遗留的 Cargo release profile 相互独立。选择不同的分发配置前，应先评估该工作负载的数值一致性与运行时间。

### LLVM 优化器

LLVM pass 需要 CMake、C++ 编译器，以及与 `rustc -vV` 中完整版本匹配的宿主 LLVM SDK。Bazel 查找对应的 `llvm-config-<major>`，也可接受显式路径。Windows 构建宿主上，将 `--repo_env=RSSN_LLVM_IMPORT_LIBRARY=/path/to/host-llvm.lib` 指向导出加载插件进程所用 LLVM C++ API 的导入库。CMake 选择宿主模块格式与链接选项。若发行版 rustc 缺少插件使用的 LLVM 导出符号，用 `--repo_env=RUSTC=/absolute/path/to/rustc` 指定兼容编译器，并可选地设置 `CARGO`。

```sh
bazel test --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:llvm_optimizer_test //:release_pass_test
bazel build --config=release --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:rustlib
bazel build --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:ffi //:ffi_static
bazel run --config=release-max --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:release_ffi -- --dist-dir dist
```

`//:ffi` 构建动态库及其适用的导入库，`//:ffi_static` 构建静态归档，`//:package_ffi_portable` 构建不含插件的版本。宿主插件作为 Rust action 输入，通过 `-Zllvm-plugins` 传给目标 rustc；独立库使用 O3 流水线并关闭 LTO，使 pass 在库构建期间运行。优化器启用可移植的幂运算、端点保护与单位对数变换；Linux x86-64 构建还使用溢出压力变换，Windows x64 MSVC 目标还启用兼容 Win64 的 libm pass。具体目标与函数是否适用由各 pass 自行判断。

对 Windows MSVC、Linux GNU 或 musl、macOS 与 FreeBSD 目标，`--define=rssn_llvm_standalone=1` 在 SDK 的 `opt` 中对 LTO 后 bitcode 运行插件。Bazel 用 `llc` 的输出替换最终代码生成对象，并把原 Cargo 链接参数回传给 rustc；ELF 与 Mach-O 路径为共享库和静态归档生成位置无关对象。对 `//:release_pass_test` 传入同样的 define，可检查该平台的共享库与静态库、导入库以及 Cargo 的依赖跟踪。

```sh
bazel test --config=release-max --define=rust_target=x86_64-pc-windows-msvc --define=rssn_llvm_standalone=1 //:release_pass_test
bazel run --config=release-max --define=rust_target=x86_64-pc-windows-msvc --define=rssn_llvm_standalone=1 //:release_ffi -- --dist-dir dist
```

发布 CI 通过以 Rust 目标三元组为键的 JSON 映射 `RSSN_RELEASE_LLVM_CONFIGS`、`RSSN_RELEASE_LLVM_IMPORT_LIBRARIES`、`RSSN_RELEASE_RUSTCS` 与 `RSSN_RELEASE_CARGOS` 读取 SDK 与编译器路径，并在 Unix 上启用 `--repo_env=RSSN_FETCH_LLVM_SDK=1`。使用 LLVM 23.1.5 时，Bazel 可在 Linux x86-64、Linux Arm64 与 macOS Arm64 上获取校验和固定的 SDK。Intel macOS 与 Windows 需自行提供 SDK，`RSSN_RELEASE_RUNNERS` 为这些三元组选择预置 runner。显式的 `RSSN_LLVM_CONFIG` 优先于下载。CI 还接受共享的 `RSSN_RUSTC` 与 `RSSN_CARGO` 路径。

### 交叉编译

设置 `--define=rust_target=<triple>`，并安装对应 Rust 目标及其原生链接器、C 工具链与 SDK。可选插件在构建宿主上运行。由 `--repo_env=RSSN_TARGET_ENV=/absolute/path/to/toolchains.json` 选中的 JSON 文件把 Rust 三元组映射到工具链环境变量，Bazel 将其作为配置输入读取。

```json
{
  "aarch64-unknown-linux-gnu": {
    "CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER": "/usr/bin/aarch64-linux-gnu-gcc",
    "CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_RUNNER": "/usr/bin/qemu-aarch64 -L /usr/aarch64-linux-gnu",
    "CC_aarch64_unknown_linux_gnu": "/usr/bin/aarch64-linux-gnu-gcc",
    "AR_aarch64_unknown_linux_gnu": "/usr/bin/aarch64-linux-gnu-ar"
  }
}
```

```sh
bazel build --config=release-max --define=rust_target=aarch64-unknown-linux-gnu \
  --repo_env=RSSN_TARGET_ENV=/absolute/path/to/toolchains.json //:ffi_distribution
```

其他三元组请选择对应的 Cargo `_LINKER` 与 `_RUNNER` 键。目标工具链可自带 C/C++ 编译器、归档器、sysroot、`PKG_CONFIG_*`、Windows 的 `INCLUDE` 与 `LIB`，或 macOS 的 `SDKROOT`。交叉构建探针只需链接器；Rust 测试可通过配置的 runner 执行。原生开发目标不需要 LLVM SDK。

## 缓存与计时

Bazel 独立跟踪声明的第一方源码、Cargo 清单与锁文件以及 LLVM 插件。Rust action 通过 Cargo 在稳定的本地源码镜像中调度编译，未改动文件保留原修改时间，因此被源码修改失效的 action 仍可复用 Cargo 指纹、第三方编译结果与 rustc 的开发 CGU 缓存。被删除的输入会从镜像中移除，工具链配置属于本地状态键的一部分。rustflags 中的发布插件路径包含库及其优化设置的摘要。分发构建使用通用 CPU 参数与确定性 RSSN 元数据。

本地构建状态默认位于 `.bazel-cache/`；Windows 上请使用较短的绝对路径，例如 `--repo_env=BAZEL_SCI_CACHE=C:/b/r`。独立的 `--disk_cache` 可保留 Bazel action 输出，`--repo_env=RSSN_SCCACHE=/path/to/sccache` 可复用已有的编译器缓存。就地替换工具链二进制或 SDK 后，先运行 `bazel sync --configure` 再测量。本地 action 依赖宿主工具链，不会调度到远程执行器。

比较发布配置时须保持同一机器、工具链、输入与目标。冷测量使用独立的缓存目录，热测量复用缓存与完全相同的调用。`--define=rssn_timings=1` 把 Cargo 计时报告写入打印出的目标目录，`--profile=/path/to/profile.gz` 测量 action 与 Bazel 开销。`--define=rssn_jobs=N` 独立于 Bazel 的调度上限设置嵌套 Cargo 与 CMake 的作业数。若要比较 crate 的并行前端，加 `--define=rssn_frontend_threads=4`；包装器只对 RSSN 应用 `-Zthreads`，并把该实验放在独立的 Cargo 缓存中。

## 基准测试

用 `bazel run //:benchmark -- NAME` 运行计时工作负载。

| 名称 | 工作负载 |
|---|---|
| `backends` | 经参考解释器、指令带与 JIT 的批量执行 |
| `engine-timing` | `tools` 配置下的端到端符号请求 |
| `extract` | 表达式提取与可达类遍历 |
| `eval-cost` | 冷启动与缓存后的求值开销 |
| `cp-als` | 三阶张量分解与扫描开销 |
| `groebner-elimination` | 分块消元与字典序 Gröbner 基 |
| `fft-plans` | 合数与二的幂次规模的正变换 |
| `parallel-kernels` | 数值内核的单 worker 与并行执行 |
| `parallel-sim` | 仿真内核的单 worker 与并行执行 |

计时示例默认使用 `tools` 配置；由测试驱动的报告使用 `test` 配置，且一次只运行一个测试。用 `RAYON_NUM_THREADS` 选择并行侧的 worker 数，例如 `RAYON_NUM_THREADS=4 bazel run //:benchmark -- parallel-kernels`。

`bazel run //:benchmark_ci -- --help` 可运行 Criterion 冒烟套件或采集全部计时报告。Linux CI 以测试模式运行 Criterion；调度 CI 时设置 `benchmark_reports` 输入可采集 Criterion 结果与全部九个计时工作负载。启用 `llvm_benchmarks` 会运行成对的 callback、lane、ABI、RustFFT、zstd 解码、doubleFast 与 FSE 工作负载；此时 Bazel 会安装固定的 Linux LLVM SDK（除非设置了 `RSSN_LLVM_CONFIG`），构建 libm 计数探针，校验成对输出并上传计时 JSON。

要跨两个检出比较同一基准，请共享绝对路径的 `CRITERION_HOME`，保持同一工具链与机器，并在较早的修订上保存基线：

```sh
bazel run //:benchmark -- engine -- economy_qr --save-baseline before
bazel run //:benchmark -- engine -- economy_qr --baseline before
```

两次运行应使用相同的源码、目标目录、特性开关、工具链与 worker 数。`polynomials` 组测量两种 Lagrange 输入布局，并在同一批点上比较标量 Horner 求值与批量内核；`fixed_prefix_scan` 比较单块扫描与固定 256 元素分块；`numerical_codec_dispatch` 测量已构造会话上的重复值调用；`mesh_triangle_areas` 用相同单元在单 worker 与四 worker 下运行，并排除池初始化开销；`special_combinatorics` 覆盖平衡与非平衡对数系数、二项式溢出与多项划分；`beta_quantiles` 覆盖区间内概率、上尾概率与解析微小尾部；`finite_field_ntt` 测量同一素数的冷启动生成器设置与缓存查找，以及两种规模下的多项式卷积，每次计时迭代前清空进程本地复用池；`kalman_history` 在三种观测数量下测量前向滤波与平滑均值。

## 分发渠道

可复用的 CI 工作流在 Linux 全特性构建上验证生成的语言绑定，并让 Python、Julia、R 与 C++ 针对同一动态库运行。发布工作流要求该 CI 结果，夜间构建同样如此。

推送与 `Cargo.toml` 一致的版本标签即可启动版本化发布工作流：它测试该标签提交，并把带校验和的 C 归档上传到草稿。发布草稿会锁定其标签与资产，并创建 GitHub release attestation。链接前请核对包版本与 SHA-256 文件，可用 `gh release verify-asset TAG ARCHIVE --repo Apich-Organization/rssn` 校验下载的归档。

默认分支的每日构建使用 UTC 标签 `nightly-YYYY-MM-DD`，每个都是不可变的 GitHub 预发布。crates.io 作业仅适用于版本化发布，且需要环境审批。**Release** 工作流的 `dry_run` 选项只执行校验与构建，不发布。
