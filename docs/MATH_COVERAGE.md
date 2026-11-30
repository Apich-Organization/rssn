# Mathematical coverage and input policies

[中文](MATH_COVERAGE.zh.md) · [Embedding kernel](KERNEL.md)

Choose an algorithm by its mathematical domain, data representation and error contract. The live manifest lists the operators in a particular build. Rust algorithms and dynamic operators may expose different interfaces to the same implementation.

## Numerical inputs

The checked ABI reports malformed shapes and unsupported domains as an error or a documented IEEE result. This includes empty tensors, inconsistent extents and storage, nonfinite values and out-of-range control parameters. Low-level Rust accessors may require valid indices. Host callbacks have their own Rust panic contract.

| Area | Input and result policy |
|---|---|
| Dense linear algebra | Checked kernels distinguish nonfinite data, shape violations and singular factorizations. `Lu::solve_into` reuses a caller-provided output of the exact dimension and requires a finite right-hand side. Use `pinv`, `lstsq_svd`, `null_space` or `orth` with an appropriate singular-value threshold for rank-deficient problems. |
| Matrix functions | Symmetric `sqrtm`, `logm`, and `powm_psd` use spectral methods and evaluate diagonal matrices entrywise. Positive semidefinite matrices may be singular for square roots and positive powers. Logarithms and negative powers of symmetric matrices require positive eigenvalues. The general real methods use Denman–Beavers or inverse scaling and squaring. |
| Statistics | Sample summaries and tests follow their per-operator missing and empty data policies. Use `percentile` with `p` in `[0,100]`. Survival-function paths retain small tail probabilities without subtracting a CDF rounded to one. Weighted empirical summaries require finite nonnegative weights and positive total weight. Zero-weight samples contribute no mass. |
| Real and complex special functions | Use documented values at poles and on branch cuts. Invalid numeric arguments can yield NaN. Complex `ln_gamma` is an analytic branch. `LambertW` takes a branch index. Complex Bessel J and I accept real order. Fresnel and the complex error-function family preserve scaled tails near floating-point limits. `bessel_i0e` removes the dominant exponential from real modified Bessel I₀ for large arguments. The Kaiser window uses this form to keep its normalization finite. |
| Exact integer algorithms | The 64-bit modular routines use exact wider intermediates. `is_prime` is deterministic for `u64`, and factorization uses Pollard–Brent. `checked_lcm` reports overflow. The discrete logarithm reduces common factors before the coprime baby-step giant-step search, whose table can require space proportional to the square root of the reduced modulus. The symbolic rule set supplies arbitrary-precision algorithms. |
| Quadrature | Tanh–sinh handles integrable endpoint singularities. Adaptive Gauss–Kronrod supplies an error estimate and `integrate_gk_breakpoints` splits at known interior discontinuities or singularities. `levin_adaptive` targets oscillatory integrals with a supplied phase derivative. Simpson and Romberg enforce work bounds. |
| ODE, SDE and roots | Solvers expose method-specific evaluation or step bounds and typed failures. Stiff deterministic problems have implicit methods. SDE methods include drift-implicit options, with different admissible noise structures and a choice of Itô or Stratonovich calculus. Brent requires a sign bracket or an endpoint root. Read the exact solver signature for tolerances and returned diagnostics. |

## Oscillatory and symbolic integrals

| Input | Method and result |
|---|---|
| Repeated amplitudes on one interval with a fixed phase, frequency and endpoints | `LevinPlan` prepares weights for reuse. Pass an amplitude or samples in node order. Slow phases use Gauss–Legendre quadrature. `levin_adaptive` compares at least two rules, starting at eight points. It requires a finite positive tolerance and a maximum of at least nine points. [1D tests](../tests/levin_plan.rs) |
| Smooth complex amplitude and phase on an oriented rectangle | The Rust `levin_2d` callback supplies the angle and both partial derivatives. Fiber solves, boundary quadrature and subdivision support nonseparable phases with stationary points. The returned error is a refinement estimate. [2D tests](../tests/levin_2d.rs) |
| A polynomial in $z$ with coefficients in $\mathbb{Q}(t,y)$, where $y^2=q(t)$ | Rust `Session::reduce_abelian` returns $F=D(G)+R$ for $D(z)=1$, $D(t)=y$, $D(y)=q'(t)/2$ and a square-free rational polynomial $q$ of degree at least three. `Exact` certifies $G$ as a primitive. `NonElementary` certifies an obstruction to an elementary primitive. `NoRationalPrimitive` leaves elementary extensions open. [Symbolic tests](../tests/abelian_reduction.rs) |

## Structured and exact domains

| Domain | Selection and input contract |
|---|---|
| Exact polynomials | `root_of(k, c0, …, cn)` uses zero-based indices. For rational coefficients it orders distinct real roots before non-real roots. `resultant` and `discriminant` require coefficients independent of the eliminated variable. [Source or tests](../tests/symbolic_rootof_order.rs) |
| Integer congruences | `crt_general` accepts compatible congruences with positive, possibly noncoprime moduli. It returns the least nonnegative residue and the least common multiple of the moduli. [Source or tests](../tests/math_number_theory.rs) |
| Exact sparse matrices | Sparse symbolic matrices retain their logical shape and combine duplicate entries exactly. Use exact elimination for rank and modular linear algebra over a specified field. [Source or tests](../tests/sparse_exact_elimination.rs) |
| Terminal ODE states | `ode::solve_fixed_final` uses the Euler, Heun or classical RK4 steps of the full trajectory solver and retains only the terminal state. [Source or tests](../src/kernels/ode.rs) |
| Finite elements | `PreparedTriangles` reuses the geometry and quadrature of P1/P2 triangular meshes across diffusion–reaction problems. The native plan and problem must share a physical reference frame. [Source or tests](../tests/fem_triangles_prepared.rs) |
| Poisson equations | `PreparedCartesianPoisson` reuses the separable Q1 stiffness spectrum on uniform square grids. [Source or tests](../tests/cartesian_poisson_prepared.rs) |
| Wave propagation | `SchrodingerPlan2D` reuses the potential, signed time increment and kinetic phases for different initial wavefunctions. [Source or tests](../tests/schrodinger_prepared.rs) |
| Cubic interpolation | `CubicSpline` supports natural, clamped and not-a-knot end conditions. Construction is linear in the number of increasing knots. Evaluation outside the grid extends the end cubic. [Source or tests](../tests/interp_shape_preserving.rs) |

For extreme special-function inputs, the following variants preserve the quantity of interest.

- `hyp2f1_cplx` evaluates the convergent positive-real Gauss value at one without intermediate Gamma overflow. [NIST DLMF §15.4.20](https://dlmf.nist.gov/15.4.E20)
- `ln_bessel_k` returns the logarithm of the modified Bessel function of the second kind for real order. A centered, scaled integral keeps the logarithm available when the ordinary function underflows or overflows. [NIST DLMF §10.32.9](https://dlmf.nist.gov/10.32.E9)
- The exact Chebyshev functions compute degrees by binary doubling and preserve the rational values at periodic arguments. `chebyshev_tu_mod` computes both residues with full-width `u64` degree and modulus. [NIST DLMF §18.5](https://dlmf.nist.gov/18.5)

## Signal processing

- `DwtPlan` retains the filters and boundary layout for same-length single-level wavelet transforms. Its Rust analysis and synthesis methods write to caller buffers. The measured manifest adapters preserve the signal dimension in both coefficient bands.

- `kernels::signal` implements orthonormal DCT-II and DST-II with their inverses using cached FFT plans. The legacy `signal::fft` and `signal::ifft` entry points and FFT convolution use the same plan and scratch pools as `kernels::fft`. Multidimensional real FFTs shrink the Hermitian axis before processing the other axes. Large independent FFT batches and STFT frames can run in parallel with deterministic ordering.
- `welch_psd` averages complete, optionally overlapping windowed frames into a one-sided power spectral density. `welch_cross_spectrum` also returns cross-spectral density using `conj(X) * Y` and magnitude-squared coherence. Coherence is zero in bins where either input has zero power. `inverse_stft` reconstructs a covered interval from full STFT spectra and rejects any sample with no nonzero window contribution. `upfirdn` applies explicit FIR taps without materializing the upsampled signal.
- The typed `num_signal_welch_psd` and `num_signal_welch_cross_spectrum` records carry separate dimensions for frequencies, density and coherence. Frequency bins use the sample rate units. Density is measured per unit frequency, and coherence is dimensionless.
- Welch accumulation partitions large workloads into fixed blocks and combines their spectra in order. `num_signal_autocovariance` centers the samples and divides by the full sample count at every lag. `num_signal_autocorrelation` normalizes by the zero-lag covariance, and `num_signal_partial_autocorrelation` uses the Yule–Walker equations. All return lags `0..=max_lag`. Covariance has squared sample units, and both forms of correlation are dimensionless.
- `analytic_signal`, `hilbert` and `analytic_envelope` use periodic boundaries. `zoom_fft` evaluates uniformly spaced frequencies in cycles per input sample via chirp convolution. Moderate transforms with matching input length, bin count, and frequency step share the convolution plan, even when the start frequency changes. The typed `num_signal_zoom_fft` operator takes and returns a vector of complex samples.
- `kernels::wavelets::wavelet_packet` decomposes both low and high branches into equal-width leaf bands, with the low branch preceding the high branch. `inverse_wavelet_packet` reconstructs a signal from that leaf matrix. `FrftPlan` reuses the eigenbasis of the discrete fractional Fourier transform for multiple orders on signals of the same length.
- One-dimensional real FFTs share their even-length packing and twiddles. Wide strided axes can run in parallel through contiguous batches. The power-of-two complex entry points in `kernels::transforms` preserve their historical scalar radix-2 rounding order.
- `fftconv::convolve_overlap_save` computes full linear convolution in independent blocks. `OverlapSavePlan` reuses the filter spectrum and scales extreme amplitudes before transforming. Its native batch operator accepts flat measured recordings and zero-based row offsets, retains empty rows, and gives the product of sample and tap units. `autocorrelate` returns the nonnegative lags of the linear autocorrelation, starting at the sum of squares.
- `firwin_lowpass` and `firwin_bandpass` design Kaiser-windowed FIR filters with cutoffs normalized to Nyquist. `frequency_response` instead takes cycles per sample, with Nyquist at 0.5. `sos_filter` accepts second-order sections, and `resample_poly` applies centered, rational-rate polyphase FIR resampling.
- The stationary wavelet pair `swt` and `iswt` uses periodic boundaries with one coefficient per sample in every band, including for odd input lengths. Both reuse the approximation buffer between levels and preserve coefficient order across worker counts. `wavelet_soft_threshold` and `wavelet_hard_threshold` denoise detail bands using a threshold in the units of the input samples.

## Weighted graphs

`kernels::graph::Graph` stores directed arcs, including self-loops and parallel arcs. `Graph::from_edges` validates a batch and reserves each adjacency list before insertion. Model an undirected weighted graph with two equally weighted arcs per edge.

| Operation | Contract |
|---|---|
| Dijkstra | Single-source shortest paths with nonnegative weights. |
| Bellman–Ford | Single-source shortest paths with negative weights, rejecting negative cycles reachable from the source. |
| DAG shortest paths | Single-source shortest paths in linear time on directed acyclic graphs, including negative weights. |
| Floyd–Warshall | All-pairs shortest paths in row-major order. A negative matrix diagonal signals a negative cycle. |
| Topological sorting, strong and weak components | Edge weights are ignored. Strong component labels follow topological order. Weak component labels follow the smallest vertex in each component. The symbolic SCC operator shares the iterative strong-component traversal. |
| Multi-source BFS and condensation | BFS reports the nearest-source hop count, with no distance for an unreachable vertex. Condensation returns topologically numbered strong components and deduplicated edges between them. |
| Articulation points and bridges | Takes one endpoint pair per undirected edge and preserves parallel edges. Returns cut vertices and bridge endpoints. |
| Prim's minimum spanning forest | Preserves all components and isolated vertices of an undirected input represented by symmetric arcs. |
| PageRank | Counts each outgoing arc separately and redistributes dangling mass uniformly. |
| Dinic maximum flow and minimum cut | Uses finite nonnegative capacities and distinct terminals. Returns the flow value and a Boolean mask for the source side of a minimum cut. |

The `num_native_graph_*` handles retain the physical dimension of edge weights. Bulk construction takes a two-column endpoint matrix and a rank-one weight tensor. Path records return `distances` in coherent edge units and `previous` as optional predecessor indices. Unreachable distances are positive infinity. Maximum flow returns its `value` in coherent capacity units and a dimensionless `source_side` mask. Native weighted graphs allow up to 256 vertices and 65,536 arcs. The maximum-flow call further limits `V² E` to 50 million. Consult the manifest for the callable names and typed schemas.

## Low-rank matrices

`kernels::lowrank::interpolative_decomposition` runs truncated column-pivoted QR to approximate a matrix using its original columns and a dimensionless coefficient matrix. The actual rank can fall below the requested maximum on rank-deficient input. `num_linear_interpolative_decomposition` accepts a native matrix handle and returns the selected column indices and the coefficients in original column order.

## Dimensions and grids

`solve_transport_sampled_nd` keeps the initial state, snapshots at the requested
step interval, and the final state if it falls between intervals. Its typed
adapter `num_grid_dimensional_solve_transport_sampled_nd` counts retained
snapshots separately from the work required to advance through all steps.

Symbolic heat, wave, Laplace and Poisson equations use one operator per family. The problem determines its spatial dimension, and compatibility aliases include `_1d`, `_2d` and `_3d`. Finite-difference families such as `heat_fd`, `wave_fd`, `poisson_fd` and `advect_fd` infer spatial rank from the input shape on the unit box. Boundary-aware variants accept Dirichlet or Neumann faces. Pure-Neumann Poisson checks source and outward-flux compatibility and returns a zero-mean result. The method-of-lines helper targets one-dimensional grids. Consult the explicit method for its supported boundary conditions.

For a disk or ball of positive radius, `pde_poisson_integral(g, radius, dimension)` extends angular boundary data throughout the interior. It returns constant data unchanged and reduces a single integer-frequency disk sine or cosine to a closed form. General data use definite integrals whose bound variables are distinct from parameters in the datum.

`sim::dimensional` uses x-fastest flat fields with axes `[nx]`, `[nx, ny]` or `[nx, ny, nz]`. The shared transport paths support advection, diffusion and their combination. The Poisson paths provide relaxation and multigrid. Other solvers include wave, Euler, geometric fields and scenario-specific simulation drivers. Scenario dimensions, field layouts and method options are part of the live scenario catalogue. Verification compares against analytical solutions, dimensional reductions, symmetry, convergence order or conservation, using `tests/sim/dimension_coverage.rs` and `tests/kernels/dimension_coverage.rs`.

The fixed-step and adaptive scalar finite-volume solvers share the same reconstruction and flux evaluation for all four schemes. They reuse work buffers across steps and keep callback evaluations in cell order. The adaptive solver controls temporal error on a fixed grid. Classical Lax–Friedrichs may require a looser tolerance because its numerical viscosity depends on the timestep. See `tests/fvm_facade_reuse.rs` and `tests/pde_adaptive.rs`.

## Selecting a callable interface

Literal term operators under `rules::numeric` accept numbers, lists and method symbols. An unresolved input or failed precondition can leave the call symbolic. Use `Session::apply_diag` to inspect reported numerical rejections. The expression-level families cover robust statistics, Fourier and wavelet transforms, `coherence`, `wavelet_packet`, `inverse_wavelet_packet`, sparse iterative solves, exact integer convolution, tensor decompositions, sampled functions, polynomial roots and grid solvers. Where indices enter the interface they are zero-based. The native numerical manifest exposes the cosine and sine transforms, analytic signal, Hilbert transform, amplitude envelope and zoom FFT under `num_signal_*`.

The typed numerical ABI additionally exposes checked records, tensors and session-owned models. It supports reusable CHOL/LU and multigrid state, tensor-train algebra, complex transform data, checked homotopy certificates and ODE/SDE objects with solver-specific controls. Discover the exact callable names and signatures in `KernelManifest` or Aevia's `aevia rssn` output. Native methods that accept Rust callbacks or borrow host storage also remain available directly. [Kernel embedding contract](KERNEL.md) · [Numerical callbacks](NUMERICAL_CALLBACKS.md)

## Statistics

`num_descriptive_quantiles` uses type-7 interpolation. `num_robust_quantiles` accepts all nine Hyndman–Fan definitions, and `num_robust_weighted_quantiles` inverts the weighted empirical CDF. Each batch shares an ordered sample, returns results in query order, and preserves the sample units. `num_robust_ecdf_batch` requires matching sample and query units and returns probabilities.

`bootstrap_ci` returns percentile intervals and `bootstrap_basic_ci` reflects the percentile bounds around the statistic of the observed sample. Both use a seeded resample stream and return a lower and upper bound for finite normalized data. The median, MAD, and IQR paths evaluate large batches across the active workers and reuse resampling storage. Aevia exposes both operations in `Rssn_Numeric`.

`num_descriptive_histogram` derives uniform edges from the sample. `num_descriptive_histogram_edges` accepts strictly increasing finite edges in the sample's units, allowing the same bins to be used across datasets. Both count interior edges in the bin above and include the highest edge in the final bin. The explicit-edge operation requires every observation to fall within the supplied range. Large samples with a modest number of bins use private counters that merge to the same integer counts for any worker count.

`num_stats_ext_adjust_p_bh`, `num_stats_ext_adjust_p_by`, and `num_stats_ext_adjust_p_holm` adjust dimensionless p-values in their original order. Benjamini–Hochberg controls the false discovery rate under independence or positive regression dependence of null tests. Benjamini–Yekutieli allows arbitrary dependence. Holm controls the family-wise error rate.

`num_native_online_covariance_push_batch` accepts a row-major observation matrix with the dimensions of the accumulator. It commits only after the entire batch succeeds, combining large shards in a fixed order regardless of worker count. `num_native_online_covariance_correlation` returns a dimensionless Pearson correlation matrix, or `None` if any column is constant or there are fewer than two observations. `num_distributions_multivariate_normal_log_pdfs` factors the covariance once for all query rows and requires data normalized to a common dimensionless reference.

## Verification map

| Area | Representative tests |
|---|---|
| Dense linear algebra, matrix functions and null spaces | `tests/math_linear_algebra.rs`, `tests/kernels/dense.rs` |
| Complex functions and real tails | `tests/math_special_complex.rs`, `tests/math_special_edges.rs`, `kernels::fresnel` regressions |
| Primality, factors, modular roots, discrete logarithms and generalized congruences | `tests/math_number_theory.rs`, `tests/symbolic_modular_exact.rs` |
| Statistics, quadrature, interpolation and inverse problems | `tests/math_numeric_edges.rs`, `tests/math_robustness.rs`, `tests/kernels/robust.rs` |
| Batched quantiles, p-value adjustment, covariance and normal density | `tests/statistics_batch.rs`, `tests/native_discrete.rs`, `tests/source_policy_math.rs` |
| ABI domain, shape and work-budget behavior | `tests/abi_fuzz.rs`, `tests/analysis_native.rs`, `tests/source_policy_math.rs` |
| Integrals, limits, sums, series and symbolic solving | `tests/math_symbolic_classics.rs`, `tests/symbolic_battery.rs` |
| Gosper antidifferences and shifted-factor order | `src/rules/calculus/gosper.rs`, `tests/symbolic_gosper.rs` |
| Finite-sum recurrence fit and held-out checks | `src/rules/calculus/recurrence.rs` |
| Direct Taylor and Laurent composition | `src/rules/calculus/powerseries.rs`, `tests/symbolic_power_series.rs` |
| Complex root branches and integer periods | `src/rules/complex/branches.rs`, `tests/symbolic_complex_branches.rs` |
| Complex ball, rectangular `Cball` and arbitrary-precision `MpComplex` | `src/kernels/complex_ball.rs`, `src/kernels/ball.rs`, `src/kernels/mp/complex.rs`, `src/kernels/mp/special_complex.rs`, `tests/complex_ball_and_mp.rs`, `tests/complex_interval_ball.rs` |
| Complex coordinates, Riemann surfaces, Wirtinger & harmonic conjugates | `src/kernels/complex_coords.rs`, `src/rules/complex/riemann.rs`, `src/rules/complex/analysis.rs`, `tests/complex_coords_branches_diff.rs` |
| Full-matrix complex special functions (`f64`, `MpComplex`, `ComplexBall`) | `src/kernels/special_complex.rs`, `src/kernels/special_complex_ext/`, `tests/complex_special_matrix.rs` |
| Special contours, path deformation, Laurent/Padé/Borel, holonomic ODE & steepest descent | `src/kernels/contour_deform.rs`, `src/kernels/analytic_continuation.rs`, `src/kernels/steepest_descent.rs`, `tests/complex_contours_asymptotics.rs` |
| Verified complex root isolation, argument principle, Rouché & 1D homotopy | `src/kernels/complex_roots.rs`, `src/rules/solve/complex_roots.rs`, `tests/complex_roots_conformal_univalent.rs` |
| Conformal mapping, Schwarz–Christoffel, Szegő/Bergman kernels & univalent theory | `src/kernels/conformal.rs`, `src/kernels/univalent.rs`, `src/rules/complex/conformal.rs`, `tests/complex_roots_conformal_univalent.rs` |
| Complex integral transforms, Riemann–Hilbert & complex Risch–Bronstein | `src/kernels/complex_transforms.rs`, `src/kernels/riemann_hilbert.rs`, `src/rules/complex/transforms.rs`, `tests/complex_transforms_rh_risch.rs` |
| Complex dynamical systems, Böttcher/Koenigs, external rays & Newton basins | `src/kernels/complex_dynamics.rs`, `src/rules/complex/dynamics.rs`, `tests/complex_dynamics.rs` |
| Finite-group isomorphism witnesses and automorphisms | `src/rules/discrete/group_theory.rs`, `tests/symbolic_group_isomorphisms.rs` |
| Presented groups and Todd–Coxeter actions | `src/rules/discrete/perm_groups.rs`, `tests/symbolic_presented_groups.rs` |
| Parallel Cayley table construction | `src/rules/discrete/perm_groups.rs`, `tests/symbolic_cayley_tables.rs` |
| F4 pair scheduling and exact matrix preparation | `src/rules/poly/f4.rs`, `tests/symbolic_groebner_f4.rs` |
| F5 signature reductions, resource limits and coefficient domains | `src/rules/poly/f5.rs`, `tests/f4_f5.rs` |
| Exact partial fractions and repeated denominator powers | `src/rules/poly/apart.rs`, `tests/math_symbolic_classics.rs` |
| Exact real-root index and separation | `src/rules/poly/rootof.rs`, `tests/symbolic_rootof_order.rs` |
| Exact rational and parameterized resultants | `src/rules/poly/univariate.rs`, `src/rules/poly/algebra.rs`, `tests/symbolic_resultant.rs` |
| Exact norms of real algebraic fields | `src/rules/solve/qe_alg.rs`, `src/rules/solve/qe_field.rs` |
| Rational square-free factorization and its typed symbol argument | `src/rules/poly/algebra.rs`, `tests/symbolic_square_free_factors.rs` |
| Sextic and septic Galois resolvents and root labels | `src/rules/poly/galois_high.rs`, `src/rules/solve/mod.rs` |
| Fixed-point Newton refinement and symbolic Gröbner defaults | `src/rules/poly/galois.rs`, `src/rules/poly/mod.rs`, `tests/f4_f5.rs` |
| Exact and sampled symbolic claim verification, including one-sided limits | `tests/symbolic_verify_residual.rs`, `tests/symbolic_verify_limit.rs` |
| Rational differential operator composition and eigenring factorization | `src/rules/ode/ore.rs`, `tests/symbolic_ode_ore.rs` |
| Formal ODE truncation and Borel–Padé evaluation | `src/rules/ode/formal.rs`, `tests/symbolic_formal_ode.rs` |
| Borel–Padé order selection and Stokes median | `src/rules/ode/resum.rs`, `tests/symbolic_borel_stokes.rs` |
| Frobenius report and conjugate branch selection | `src/rules/ode/frobenius.rs`, `tests/symbolic_frobenius_embeddings.rs` |
| Shared symbolic polynomial expansion and exact exponent limits | `tests/symbolic_poly_repr.rs` |
| Scientific layouts and invariants | `tests/native_*.rs`, `tests/dimensioned_coverage.rs` |
| Signal analysis, FIR resampling, directed graph traversal | `tests/numerical_signal_graph.rs` |
| Real tensor FFTs, cosine and sine transforms, Hilbert, zoom FFT, coherence, wavelet packets, stationary wavelets, overlap-save convolution, and digital filtering | `tests/signal_transforms.rs` |
| Weighted paths, minimum cuts, graph isomorphism and native graph schemas | `tests/kernels/graph.rs`, `tests/native_discrete.rs` |
| Low-rank approximation and units of interpolation coefficients | `src/kernels/lowrank.rs`, `tests/native_linear.rs` |
| Optimisation, control, time series, survival, MCMC, meshes, CAD and arbitrary precision | unit tests in `src/kernels/{convex,milp,glm,timeseries,survival,mcmc,control,meshgen,cad,mp}/` |

The symbolic battery distinguishes exact-value checks from documented requests that remain unresolved in symbolic mode. Use the named test as the source of its expected behavior. Numerical answers also depend on precision, conditioning and the applicable error thresholds.
