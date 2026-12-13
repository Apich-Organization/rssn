# RSSN language bindings

[English](README.md) | [简体中文](README.zh-CN.md)

All four clients use the same RSSN C ABI. Use a session to build expressions, compute answers, register numerical callbacks and work with native tensors or solver handles.

| Language | Load | API and installation |
|---|---|---|
| Python | `import rssn` | [ctypes client](python/README.md) |
| Julia | `using RSSN` | [ccall client](julia/README.md) |
| C++17 | `#include "rssn/ops.hpp"` | [Header-only client](cpp/README.md) |
| R | `library(rssn)` | [R package](r/README.md) |

## Loading the library

In a release SDK, set `RSSN_LIB` to the absolute path of the extracted directory containing `librssn.so`, `librssn.dylib` or `rssn.dll`. To build the native library in a source checkout, run

```sh
bazel build //:ffi_dev
export RSSN_LIB="$PWD/bazel-bin/ffi_dev/ffi"
```

In PowerShell use `$env:RSSN_LIB = (Join-Path $PWD "bazel-bin/ffi_dev/ffi")`. Keep the Windows import library beside the DLL for C++ linkage.

## Choosing an entry point

| Input and result | Entry point |
|---|---|
| A formula such as a derivative | Build an unevaluated term with `diff` and pass it to `compute`. Supply bindings and a numeric target for a value at a point. |
| Several independent requests | `compute_all` returns answers in input order. |
| Native tensors, records, callbacks and solver handles | `call_value` accepts values owned by the session. Use the language-specific checked facade or a key from `op_info` to select an overload. |
| A physical quantity | The configuration specifies dimensions and checking mode. Answers report the inferred dimension and diagnostic codes. |

Terms belong to their creating session. In C++, keep the session alive while using its terms, and retain callback registrations for all calls that use them. Use a separate session for each calling thread. [ABI contract](api/CONTRACT.md) · [Callback and tensor examples](examples/README.md)

## Full-width integers

Python and Julia preserve exact integers and rational terms even when the numerator or denominator exceeds 64 bits. In C++ and R, use `value_integer_decimal` to construct a wide integer from decimal text.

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

## Execution backends

Query `available_backends` before choosing a device. The selection made by `set_default_backend` applies across sessions. Use `auto` to restore the automatic policy. Julia uses `set_default_backend!`, and the R functions take the `rssn_` prefix. Inspect the loaded manifest's `features.npy` before using the in-memory NumPy codec. [Backend guide](../docs/BACKENDS.md)

A selected GPU also applies to eligible simulation calls through the same operator names, including `num_grid_dimensional_advance_transport_nd`, `num_grid_fdm_solve_heat_3d` and `num_native_fdtd_model_run_final`. Device selection preserves each operator's argument and result schema. [Simulation coverage](../docs/BACKENDS.md#simulation-acceleration)

## Verification and regeneration

The binding suite builds one library, runs the shared conformance cases and executes the language examples in both editions of these guides.

```sh
bazel test //:bindings_check_test //:bindings_test
```

Edit the shared inputs and expected statuses in `tests/cases.tsv`. Run `python bindings/tests/make_cases.py` from the repository root to sync the Julia package. Use `python bindings/tests/run_conformance.py --record` only when intentionally updating expected answers. An unexpected status leaves the original table unchanged.

Regenerate the checked-in operator facades with `bazel run //:refresh_bindings` after changing the kernel manifest. [API contract](api/CONTRACT.md) · [Shared test cases](tests/cases.tsv)
