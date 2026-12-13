# Documentation index

[中文](README.zh.md)

Start with [../ARCHITECTURE.md](../ARCHITECTURE.md) for the overall design and
[../README.md](../README.md) for features and how to run the tests. Each guide
below covers one subject end to end; runnable examples live in
[../examples](../examples).

| Document | Subject |
|---|---|
| [PERIODS.md](PERIODS.md) · [中文](PERIODS.zh.md) | Picard–Fuchs equations, Gauss–Manin systems, moving endpoints and exact normalized Euler series |
| [RECURSIVE_INTEGRATION.md](RECURSIVE_INTEGRATION.md) · [中文](RECURSIVE_INTEGRATION.zh.md) | Differential towers, exact residuals and replay of elementary obstructions |
| [ALGEBRAIC_INTEGRATION.md](ALGEBRAIC_INTEGRATION.md) · [中文](ALGEBRAIC_INTEGRATION.zh.md) | Kummer covers, ramified poles, residues at infinity and real quadratic twists |
| [FILON.md](FILON.md) · [中文](FILON.zh.md) | Reusable panel approximations for nonuniform Fourier queries |
| [KRYLOV_RECYCLING.md](KRYLOV_RECYCLING.md) · [中文](KRYLOV_RECYCLING.zh.md) | Block residual minimization, rank selection and subspace transfer between linear systems |
| [BUILDING.md](BUILDING.md) · [中文](BUILDING.zh.md) | Toolchain, Bazel and Cargo targets, generated headers, required build inputs, release and cross-compilation, caching, benchmarks, distribution channels |
| [BACKENDS.md](BACKENDS.md) · [中文](BACKENDS.zh.md) | Compilation and execution: tape, JIT, LIR, devices and buffers, GPU source targets and precision, launch fusion, simulation acceleration, adding a device |
| [KERNEL.md](KERNEL.md) · [中文](KERNEL.zh.md) | The embedding kernel: manifest, signatures, dynamic calls, host callbacks, plugins, values, structured results, the C ABI |
| [SYMBOLIC_REASONING.md](SYMBOLIC_REASONING.md) · [中文](SYMBOLIC_REASONING.zh.md) | Scoped premises, typed proof replay, conditional rewrites, integration diagnostics, convergence and measure interchange |
| [ALGORITHM_BOUNDS.md](ALGORITHM_BOUNDS.md) · [中文](ALGORITHM_BOUNDS.zh.md) | Joint DAG extraction, exact linear certificates, FGLM, residual Wiedemann and matrix function error estimates |
| [RESOLUTION_AND_CSE.md](RESOLUTION_AND_CSE.md) · [中文](RESOLUTION_AND_CSE.zh.md) | Signed resolution, exact arithmetic conflicts, and incidence optimization for shared sums and products |
| [HYPERELLIPTIC_TWISTS.md](HYPERELLIPTIC_TWISTS.md) · [中文](HYPERELLIPTIC_TWISTS.zh.md) | Residue spectra, principal multiples and real arctangent charts on hyperelliptic curves |
| [GOSPER.md](GOSPER.md) · [中文](GOSPER.zh.md) | Integer shift orbits, banded antidifference equations and independently checked obstructions |
| [SCHUR_KERNELS.md](SCHUR_KERNELS.md) · [中文](SCHUR_KERNELS.zh.md) | Complex QR deflation, Krylov–Schur residuals and wavefront Sylvester solves |
| [CONGRUENCE.md](CONGRUENCE.md) · [中文](CONGRUENCE.zh.md) | Differential congruence repair, proof-aware grouping and AC matching |
| [MULTIFACTOR.md](MULTIFACTOR.md) · [中文](MULTIFACTOR.zh.md) | Affine sections, modular incidence constraints and exact multivariate factor reconstruction |
| [HOMOTOPY_TUBES.md](HOMOTOPY_TUBES.md) · [中文](HOMOTOPY_TUBES.zh.md) | Continuous path proofs, first return, permutations and signed block actions |
| [TT_CROSS.md](TT_CROSS.md) · [中文](TT_CROSS.zh.md) | Adaptive tensor cross interpolation, validation and weighted sums |
| [NUMERICS.md](NUMERICS.md) · [中文](NUMERICS.zh.md) | Numerical operators: input policies, callback-driven solvers, and per-domain conventions from linear algebra to control, statistics and grids |
| [DIMENSIONS.md](DIMENSIONS.md) · [中文](DIMENSIONS.zh.md) | Dimension algebra, unit conversion, affine quantities, inference and the embedding API |

Outside this directory: [../CONTRIBUTING.md](../CONTRIBUTING.md) (workflow and
checks), [../CHANGELOG.md](../CHANGELOG.md), [../SECURITY.md](../SECURITY.md),
[../bindings/README.md](../bindings/README.md) (Python, Julia, C++, and R bindings),
and the generator documentation in
[../tools/rssn-api-gen/README.md](../tools/rssn-api-gen/README.md).
