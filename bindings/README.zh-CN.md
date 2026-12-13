# RSSN 语言绑定

[English](README.md) | [简体中文](README.zh-CN.md)

四种客户端共用 RSSN 的 C ABI。在一个会话中可以构建表达式、求值、注册数值回调，也可以操作原生张量和求解器句柄。

| 语言 | 加载方式 | API 与安装 |
|---|---|---|
| Python | `import rssn` | [ctypes 客户端](python/README.zh-CN.md) |
| Julia | `using RSSN` | [ccall 客户端](julia/README.zh-CN.md) |
| C++17 | `#include "rssn/ops.hpp"` | [纯头文件客户端](cpp/README.zh-CN.md) |
| R | `library(rssn)` | [R 包](r/README.zh-CN.md) |

## 加载原生库

使用发布版 SDK 时，将 `RSSN_LIB` 设为解压目录的绝对路径。该目录中应有 `librssn.so`、`librssn.dylib` 或 `rssn.dll`。在源码目录可使用以下命令构建原生库。

```sh
bazel build //:ffi_dev
export RSSN_LIB="$PWD/bazel-bin/ffi_dev/ffi"
```

在 PowerShell 中使用 `$env:RSSN_LIB = (Join-Path $PWD "bazel-bin/ffi_dev/ffi")`。在 Windows 上构建 C++ 客户端时，将导入库放在 DLL 旁边。

## 选择调用入口

| 输入与结果 | 入口 |
|---|---|
| 导数等公式 | 用 `diff` 等算子构建待求值的项，再调用 `compute`。若要求某点的数值，可在配置中绑定变量并设定数值目标。 |
| 多个独立请求 | `compute_all` 按输入顺序返回各请求的结果。 |
| 原生张量、记录、回调和求解器句柄 | `call_value` 接受当前会话拥有的值。可以使用各语言带签名检查的入口，或通过 `op_info` 取得键，选择指定重载。 |
| 物理量 | 在配置中声明量纲并设置检查模式。结果包含推导的量纲与诊断代码。 |

项归创建它的会话所有。C++ 中应保证会话的生命期覆盖项的使用期，并在调用回调期间保留注册对象。各调用线程使用独立会话。[ABI 约定](api/CONTRACT.zh-CN.md) · [宿主回调与张量示例](examples/README.zh-CN.md)

## 任意精度整数

Python 和 Julia 可以保留任意精度的整数与有理数项，即使分子或分母超过 64 位也能精确表示。在 C++ 与 R 中，可用 `value_integer_decimal` 从十进制文本构造大整数。

```python
from fractions import Fraction
import rssn

with rssn.Session() as s:
    n = (1 << 95) + 1
    q = Fraction(n, 7)
    assert s.term(q).text == str(q)
    assert s.compute(s.apply("add", n, 1)).text == str(n + 1)
```

```julia
using RSSN

s = Session()
try
    n = (big(1) << 95) + 1
    q = n // 7
    @assert text(term(s, q)) == string(numerator(q), "/", denominator(q))
finally
    close(s)
end
```

## 执行后端、NumPy 与宽整数

用 `available_backends` 查询可用设备。通过 `set_default_backend` 设置的默认后端在各会话间共享，传入 `auto` 可恢复自动选择。Julia 的设置函数名为 `set_default_backend!`，R 的函数名带 `rssn_` 前缀。使用内存中的 NumPy 编解码器前，可检查已加载库的清单字段 `features.npy`。[后端指南](../docs/BACKENDS.zh.md)

选定的 GPU 同样适用于满足条件的现有仿真算子，包括 `num_grid_dimensional_advance_transport_nd`、`num_grid_fdm_solve_heat_3d` 和 `num_native_fdtd_model_run_final`。切换设备时，算子的参数与结果格式保持一致。[仿真覆盖](../docs/BACKENDS.zh.md#仿真加速)

## 验证与生成

绑定测试会构建一个共享库，在其上运行跨语言一致性用例，并实际执行中英文指南里的各语言示例。

```sh
bazel test //:bindings_check_test //:bindings_test
```

共享输入和预期状态在 `tests/cases.tsv` 中维护。从仓库根目录运行 `python bindings/tests/make_cases.py`，即可同步 Julia 包中的副本。只有需要更新预期答案时才运行 `python bindings/tests/run_conformance.py --record`。如果实际状态与预期不符，原表保持不变。

修改内核清单后，可运行 `bazel run //:refresh_bindings` 重新生成仓库中的算子封装。[API 约定](api/CONTRACT.zh-CN.md) · [共享测试用例](tests/cases.tsv)
