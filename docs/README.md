# Documentation index

[中文](README.zh.md)

Start with [../ARCHITECTURE.md](../ARCHITECTURE.md) for the overall design and
[../README.md](../README.md) for features and how to run the tests. Each guide
below covers one subject end to end; runnable examples live in
[../examples](../examples).

| Document | Subject |
|---|---|
| [BUILDING.md](BUILDING.md) · [中文](BUILDING.zh.md) | Toolchain, Bazel and Cargo targets, generated headers, required build inputs, release and cross-compilation, caching, benchmarks, distribution channels |
| [BACKENDS.md](BACKENDS.md) · [中文](BACKENDS.zh.md) | Compilation and execution: tape, JIT, LIR, devices and buffers, GPU source targets and precision, launch fusion, simulation acceleration, adding a device |
| [KERNEL.md](KERNEL.md) · [中文](KERNEL.zh.md) | The embedding kernel: manifest, signatures, dynamic calls, host callbacks, plugins, values, structured results, the C ABI |
| [SYMBOLIC_REASONING.md](SYMBOLIC_REASONING.md) · [中文](SYMBOLIC_REASONING.zh.md) | Scoped premises, typed proof replay, conditional rewrites, integration diagnostics, convergence and measure interchange |
| [NUMERICS.md](NUMERICS.md) · [中文](NUMERICS.zh.md) | Numerical operators: input policies, callback-driven solvers, and per-domain conventions from linear algebra to control, statistics and grids |
| [DIMENSIONS.md](DIMENSIONS.md) · [中文](DIMENSIONS.zh.md) | Dimension algebra, unit conversion, affine quantities, inference and the embedding API |

Outside this directory: [../CONTRIBUTING.md](../CONTRIBUTING.md) (workflow and
checks), [../CHANGELOG.md](../CHANGELOG.md), [../SECURITY.md](../SECURITY.md),
[../bindings/README.md](../bindings/README.md) (Python, Julia, C++, and R bindings),
and the generator documentation in
[../tools/rssn-api-gen/README.md](../tools/rssn-api-gen/README.md).
