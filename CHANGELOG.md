# Changelog

[简体中文](CHANGELOG.zh-CN.md)

This project follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added

- The symbolic Session analyzes supported mixed differential towers with checked primitives, exact residuals, and replayable obstructions. Trager reductions cover supported absolute and relative algebraic curves, and registered identities extend selected residuals to special functions. [Integration and proof guide](docs/SYMBOLIC_REASONING.md)
- Scoped exact-real and analytic premises feed an independent checker and the e-graph's conditional rewrite path. Typed higher-order search has explicit limits, checked binders and quantifiers, and reports the provenance of accepted equalities. [Architecture](ARCHITECTURE.md#scoped-deduction-and-integration-decisions)
- Fubini, Tonelli and convergence decisions share a checkable measure model with dependent bounds, weighted and restricted products, some joint singularities, and finite conditional measures. [Finite joint measures](docs/FINITE_JOINT_MEASURES.md)
- Operator contracts apply to pinned and dynamic calls, and an independent executable LIR check verifies binary64 requirements and return facts before specialization.

### Fixed

- The optimizer uses the Basin 4.0 state and projected-tolerance APIs. It reports the selected evaluated record when available and preserves the final iterate when the solver has no evaluated selection. [Optimizer tests](tests/kernels/optimize.rs)

## [0.3.0]

### Added

- One rule engine handles simplification, calculus, equations and numerical evaluation. Dimension and unit checks apply to symbolic expressions, structured values and host callbacks. A deterministic manifest describes the same operator signatures the kernel dispatches.
- Exact Abelian reduction on quadratic differential fields returns an antiderivative certificate or an obstruction when the theorem applies. The release tests verify identities on genus-5 and genus-20 curves with independent SymPy arithmetic. Creative telescoping derives recurrences and rational certificates for hypergeometric sums. [Exact reduction](tests/abelian_reduction.rs) · [Creative telescoping](examples/creative_telescoping.rs)
- Prepared Levin quadrature reuses a one-dimensional phase across amplitudes. Adaptive two-dimensional Levin integration handles coupled phases on rectangles. Matrix Riemann–Hilbert solutions use Cauchy product integration for near-cut evaluations. Not-a-knot cubic spline construction takes linear time and storage. [Numerical coverage and limits](docs/NUMERICS.md)
- The expanded kernels cover exact and multiprecision arithmetic, complex analysis, dense and sparse linear algebra, optimization, statistics, control and simulation. Prepared meshes, factorizations and time steppers support repeated solves. Table and scientific file I/O include CSV, JSON, NumPy, Parquet, HDF5 and netCDF. [Runnable examples](examples/README.md)
- Analytic Lorentz flow advances positions and momenta in constant electromagnetic fields, including null crossed fields, with an observer-time step and midpoint sampling for smooth varying fields. [Charged particle example](examples/relativistic_particle.rs)
- Explicit heat, transport, wave and FDTD solvers and generic RK4 and Dormand–Prince ensembles can keep their state on a selected GPU. CPU kernels accelerate stencils, N-body and particle updates, and time-stepping stage arithmetic. Zero-field Ising enumeration counts energy levels exactly with Gray-code updates. [Simulation acceleration](docs/BACKENDS.md#simulation-acceleration)
- Independent symbolic requests run on private graphs and return in input order. CPU kernels share FFT plans and scratch storage. Repeated evaluation can use compiled tapes, optional Cranelift JIT or supported wgpu device kernels. [Backend guide](docs/BACKENDS.md)
- The four SDKs share the C value ABI, including exact integers, dimensioned values, tensor shapes, structured results and host callbacks. Batch calls report diagnostics per request. The embedding guide describes handle ownership and manifest compatibility. [Binding guide](bindings/README.md) · [Embedding guide](docs/KERNEL.md)

### Changed

- Port Rust callers to `rssn::api::Session` for symbolic work and `rssn::kernels` for direct numerical calls. Terms belong to their creating session. Rebuild native clients with the shipped 0.3.0 headers and libraries. [Rust quickstart](README.md) · [C and embedding guide](docs/KERNEL.md)
- Source builds require Rust 1.100 or newer. Cargo builds an `rlib` by default. Bazel builds and packages the C libraries and the Python, Julia, R and C++ SDKs. Optimizer callers can migrate to `kernels::optimize`, which uses `basin` and accepts closure-based objectives and box bounds, with explicit termination results. [Build guide](docs/BUILDING.md) · [Binding guide](bindings/README.md)

### Removed

- The per-operator C FFI from 0.2 was replaced by the value and session interfaces. See the [embedding guide](docs/KERNEL.md) for the new calls.

### Fixed

- Rust and C++ computations enforce term ownership so identical node numbers in different sessions cannot alias.
- Abelian polynomial reduction handles the lowest reducible degree. Rectangular Levin integration preserves representable results at extreme scales.
- Scaled statistics and complex scalar arithmetic preserve representable results for more extreme inputs. Banded LU uses contiguous storage and rejects nonfinite elimination results.
- ETDRK4 evaluates the complex coefficient functions directly, including their finite limits at zero. Constant forcing of a zero mode now reproduces the ordinary Runge–Kutta step. [Spectral solver](src/sim/spectral.rs)
- Double-single GPU logarithms use an explicit range reduction and series evaluation, which preserves precision for small positive values on Intel Arc. [GPU precision](docs/BACKENDS.md#gpu-source-targets-and-precision)
- Python and Julia preserve booleans, wide integers, complex values and tensor shapes across native calls. Julia also preserves rational values. [Value contract](bindings/api/CONTRACT.md)

[Unreleased]: https://github.com/Apich-Organization/rssn/compare/v0.3.0...HEAD
[0.3.0]: https://github.com/Apich-Organization/rssn/compare/8b0ac97de9e15d446a38cddede3f50649d262564...v0.3.0
