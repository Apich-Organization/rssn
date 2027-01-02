# Changelog

[简体中文](CHANGELOG.zh-CN.md)

This project follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and [Semantic Versioning](https://semver.org/).

## [Unreleased]

- Use sequential faer matrix multiplication on Wasm to avoid the unsupported atomic-wait dependency. Compare the polynomial length bound in a fixed-width type on 32-bit targets. Use a browser-compatible monotonic clock for symbolic computation. See the [browser build notes](docs/BUILDING.md#browser-builds-with-cargo).
- Real FFTs and fractional Fourier transforms preserve tiny inputs by scaling before projection. Conic integration avoids cancellation on the negative tail, and ODE solvers respect user-defined operators with hypergeometric names.
- Typed proofs favor direct equality evidence and retain local arithmetic hypotheses even in the presence of unrelated propositions.
- Exponential-tower integration solves rational differential equations from both Laurent edges and recovers short resonant blocks by polynomial inversion.
- Typed arithmetic and the graph bridge share exact quadratic projections. Scoped commutative matching tracks repeated captures with reversible multiplicities.
- Fractional Fourier plans use independent reflection modes, reducing fixed-precision planning work from cubic to quadratic.
- Symbolic integration solves coupled tangent coefficients over logarithmic and exponential towers. Typed graph proofs now replay built-in point substitutions with lexical scoping.
- Numeric witnesses wake blocked expressions in sweep order. Multidimensional real FFTs process strided lanes in parallel and use half-length complex transforms on even real axes.
- Integration now reduces conic differentials with linear and quadratic residual poles and reconstructs rational solutions of mixed tower equations by differential congruences.
- Typed theorem application joins guard witnesses modulo scoped equality and replays substitutions. Commutative matching filters sparse assignment domains without a displacement matrix.
- Integration can certify nonconstant relative residues on ramified algebraic covers. Weighted indicial pencils give coordinate-wise pole and growth bounds for coupled rational differential systems.
- Certified commutative congruence now considers alternative operand pairings by balancing multiplicities under each candidate proof support. Graph rebuilds project free-variable analysis onto the surviving symbol set.
- Algebraic integration uses power traces to find rational logarithmic weights at ramified places, irreducible finite fibers and infinity. Rational linear systems split the pivot minor into independent blocks, and modular nullspace candidates require exact verification.
- Typed proof search exchanges proved equalities between ordered arithmetic and function congruence. Expression extraction updates wide sums per changed child occurrence and stores reverse dependencies contiguously.
- Symbolic integration now shares a differential basis across contiguous generalized hypergeometric functions with rational parameters and rational pullbacks.
- Typed equality search reclaims obsolete signatures and uses redundant input equalities to shorten independently replayed explanations.
- Tanh–sinh quadrature estimates missing power and power-log endpoint tails. For large permuted triangular matrices, `expm` chooses the expansion from the longest path and diagonal spread.

## [0.3.1] - 2026-12-13

### Proofs and symbolic computation

- A shared judgment checker connects the slotted e-graph, proposition graph and proof DAG. Sessions verify scoped theorems, branch merges, higher-order witnesses, polynomial signs and sum-of-squares certificates. Proof diagnostics retain missing premises and provenance. [Reasoning guide](docs/SYMBOLIC_REASONING.md)
- Applications can register operators, predicates, implications and commutativity rules. Contracts apply to both pinned and named calls. Compiled scalar paths verify binary64 requirements and return facts. [Proof and registration example](examples/automated_proving_and_interchange.rs)
- Shared-expression extraction accounts for common subgraphs and deferred branches. Matching filters repeated variables, shards large searches and distinguishes exhausted search budgets from result limits. Substitution avoids capture under binders. [Resolution and sharing](docs/RESOLUTION_AND_CSE.md)

### Calculus and algebra

- Direct F4 runs expose matrix sizes, pair counts and reductions through `f4_basis_with_stats_in`, including work completed before a limit stops the run.

- Risch–Trager–Bronstein integration handles mixed differential towers, rational and tangent differential equations, algebraic curves and selected special-function residuals. Hermite reduction handles repeated complex poles. Supported results carry replayable identities or obstructions. [Algebraic integration](docs/ALGEBRAIC_INTEGRATION.md)
- Parameter integrals include moving endpoints. Newton–Puiseux expansions support local integration. Gosper and Zeilberger summation use exact shift reductions and normalized remainders. Gruntz limits track cancellation and recursion budgets. [Periods](docs/PERIODS.md) · [Local expansions](docs/LOCAL_EXPANSIONS.md) · [Summation](docs/GOSPER.md)
- Fubini, Tonelli and convergence checks share dependent bounds, weighted products, singularities and finite joint measures. Mixed partial interchange requires `C2Binary`. [Finite joint measures](docs/SYMBOLIC_REASONING.md#check-interchange-and-convergence)
- Multivariate factorization uses affine sections and modular recombination. Gröbner certificates, sparse FGLM and Wiedemann reductions extend exact solving. CAD rebuilds projections on degree drops and nullification. Complex polynomial solvers validate coefficients and reject transcendental input.
- Integer factorization combines close-ratio searches, Pollard–Brent, ECM and a block quadratic sieve. Diophantine solvers handle more variables and signed ordered representations as sums of two squares.

### Numerical methods and simulation

- AArch64 NEON and RISC-V V now cover time stepping, particle updates and stencils. Linux RV64GC also dispatches real and complex vector kernels at runtime. Direct Cargo builds no longer inherit the host CPU.

- Verified complex root clusters, homotopy paths and loop groups complement mixed Taylor derivatives, implicit adjoints and adaptive tensor-train cross approximation. [Continuation](docs/HOMOTOPY_TUBES.md) · [Tensor trains](docs/TT_CROSS.md)
- Block Krylov and GCROT reuse subspaces across solves. Lanczos shares projections across matrix functions. Schur and Sylvester kernels improve deflation and parallel execution. Krylov–Schur counts final residual checks in `matvecs`. [Krylov methods](docs/KRYLOV_RECYCLING.md)
- Quadrature adds hp adaptation, Smolyak grids, reusable Filon–Legendre plans and Levin methods for stationary points and coupled Bessel oscillators. Time integration adds parallel extrapolation and Parareal. [Numerical methods](docs/NUMERICS.md)
- `ode_series` accepts orders through 60. Adaptive RK4 accepts zero absolute tolerance for relative-only control. Solvers check callback widths, singular starts and nonfinite objectives. Simulation requests reject unknown fields and invalid parameters. DG Euler uses a limiter by default.
- Both forms of `hyperpfq` use checked continuation. Signed orders are available for the complex exponential integral. Fixes cover distribution endpoints, improper tails, metric symmetry, the pressure unit barye and dimensional propagation through physical constants.

### API changes and migration

- The manifest covers 6,373 operators. Source declarations account for 4,608, reviewed signatures for 1,179 and replayed witnesses for 586. Every `num_*` operator requires a declaration. Deterministic witness mining rejects incomplete replacements and preserves the previous table on failure.
- `graph_canonical_form` returns canonical indices and adjacency. Use `graph_canonical_labeling` for the input permutation. Undirected flow uses the final net amount. Matrix operations `madd` and `matmul` require at least two operands. Optional topology, Lie and symmetry arguments have explicit overloads.
- Symbolic `mode` returns `None` on ties and `primitive_root` returns `None` for noncyclic unit groups. The value ABI uses an empty `None` variant. The numeric descriptive kernel still chooses the smallest tied value.

### Bindings and distribution

- The C ABI and Python, C++, Julia and R SDKs expose proofs, polynomial signs, interchange, branching and registration. Bindings preserve exact tensor cells, binary literals and backend errors. Python uses registered names for discovery. R preserves array shapes and rejects NUL escapes. Julia resolves release artifacts through Artifacts.
- Linux Vulkan paths omit driver labels to avoid a loader crash while keeping validation. The SDK checks macOS install names and deployment targets. All four SDKs share 82 conformance cases. Release workflows support publication from existing artifacts and respect dry runs.
- Updated Basin 4.1 solver selection, wgpu 31, Cranelift, bincode-next, Julia and CI actions. Bazel and CI verify third-party notices with `//:attributions_check_test`. Run `//:refresh_attributions` after dependency changes.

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

[Unreleased]: https://github.com/Apich-Organization/rssn/compare/v0.3.1...HEAD
[0.3.1]: https://github.com/Apich-Organization/rssn/compare/v0.3.0...v0.3.1
[0.3.0]: https://github.com/Apich-Organization/rssn/compare/8b0ac97de9e15d446a38cddede3f50649d262564...v0.3.0
