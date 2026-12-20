# Numerical operators and their contracts

[中文](NUMERICS.zh.md) · [Embedding kernel](KERNEL.md) · [Execution backends](BACKENDS.md)

Choose an algorithm by its mathematical domain, data representation and error
contract. The live manifest lists the operators in a particular build. Rust
algorithms and dynamic operators may expose different interfaces to the same
implementation, so this guide documents the checked ABI's conventions: which
inputs are accepted, what a result means, and where the behaviour is verified.

## Choosing an interface

Literal term operators under `rules::numeric` accept numbers, lists and method
symbols. An unresolved input or failed precondition can leave the call symbolic;
use `Session::apply_diag` to inspect reported numerical rejections. The
expression-level families cover robust statistics, Fourier and wavelet
transforms, `coherence`, `wavelet_packet`, `inverse_wavelet_packet`, sparse
iterative solves, exact integer convolution, tensor decompositions, sampled
functions, polynomial roots and grid solvers. Where indices enter the interface
they are zero-based. The native numerical manifest exposes the cosine and sine
transforms, analytic signal, Hilbert transform, amplitude envelope and zoom FFT
under `num_signal_*`.

The typed numerical ABI additionally exposes checked records, tensors and
session-owned models. It supports reusable CHOL/LU and multigrid state,
tensor-train algebra, complex transform data, checked homotopy certificates and
ODE/SDE objects with solver-specific controls. Discover the exact callable names
and signatures in `KernelManifest` or Aevia's `aevia rssn` output. Native methods
that accept Rust callbacks or borrow host storage also remain available directly.

## Numerical inputs

The checked ABI reports malformed shapes and unsupported domains as an error or
a documented IEEE result. This includes empty tensors, inconsistent extents and
storage, nonfinite values and out-of-range control parameters. Low-level Rust
accessors may require valid indices. Host callbacks have their own Rust panic
contract.

| Area | Input and result policy |
|---|---|
| Dense linear algebra | Checked kernels distinguish nonfinite data, shape violations and singular factorizations. `Lu::solve_into` reuses a caller-provided output of the exact dimension and requires a finite right-hand side. Use `pinv`, `lstsq_svd`, `null_space` or `orth` with an appropriate singular-value threshold for rank-deficient problems. |
| Matrix functions | Symmetric `sqrtm`, `logm` and `powm_psd` use spectral methods and evaluate diagonal matrices entrywise. Positive semidefinite matrices may be singular for square roots and positive powers. Logarithms and negative powers of symmetric matrices require positive eigenvalues. The general real methods use Denman–Beavers or inverse scaling and squaring. For a large 1-norm and an acyclic off-diagonal graph, `expm` bounds series truncation separately for each path using the longest path and diagonal spread. Cancellation between paths can still magnify relative error. |
| Statistics | Sample summaries and tests follow their per-operator missing and empty data policies. Use `percentile` with `p` in `[0,100]`. Survival-function paths retain small tail probabilities without subtracting a CDF rounded to one. Weighted empirical summaries require finite nonnegative weights and positive total weight; zero-weight samples contribute no mass. |
| Real and complex special functions | Use documented values at poles and on branch cuts. Invalid numeric arguments can yield NaN. Complex `ln_gamma` is an analytic branch. `LambertW` takes a branch index. Complex Bessel J and I accept real order. Fresnel and the complex error-function family preserve scaled tails near floating-point limits. `bessel_i0e` removes the dominant exponential from real modified Bessel I₀ for large arguments; the Kaiser window uses this form to keep its normalization finite. |
| Exact integer algorithms | The 64-bit modular routines use exact wider intermediates. `is_prime` is deterministic for `u64`, and factorization uses Pollard–Brent. `checked_lcm` reports overflow. The discrete logarithm reduces common factors before the coprime baby-step giant-step search, whose table can require space proportional to the square root of the reduced modulus. The symbolic rule set supplies arbitrary-precision algorithms. |
| Quadrature | Tanh–sinh handles integrable endpoint singularities. Adaptive Gauss–Kronrod supplies an error estimate, and `integrate_gk_breakpoints` splits at known interior discontinuities or singularities. `levin_adaptive` targets oscillatory integrals with a supplied phase derivative. Simpson and Romberg enforce work bounds. Geometric samples estimate power and power-log tails lost when nodes round to the endpoints. The estimate cannot rule out changes in behavior beyond the closest sample. |
| ODE, SDE and roots | Solvers expose method-specific evaluation or step bounds and typed failures. Stiff deterministic problems have implicit methods. SDE methods include drift-implicit options, with different admissible noise structures and a choice of Itô or Stratonovich calculus. Brent requires a sign bracket or an endpoint root. Read the exact solver signature for tolerances and returned diagnostics. |

## Callback-driven solvers

The `numerical_callback` rule set registers serial, effectful numerical
operations through the same manifest and dynamic-call protocol as other RSSN
operators. Each trailing function argument is a `CallbackRef` registered in the
call's `CallCtx`; the bank snapshots its concrete signature on registration. The
name-based and pinned `OpKey` entry points use the same evaluator. Registering a
callback is described in [the embedding kernel](KERNEL.md#host-callbacks).

| Operator | Ordinary arguments | Callback | Result fields |
|---|---|---|---|
| `num_integrate` | `a`, `b`, absolute tolerance, relative tolerance, panel budget | `Float[D] -> Float[E]` | `value: Float[D*E]`, `error: Float[D*E]`, `evaluations`, `converged` |
| `num_brent` | `a`, `b`, positive argument tolerance, positive iteration budget | `Float[D] -> Float[E]` | `root: Float[D]`, `evaluations` |
| `num_brent_with_bracket` | same bracket arguments | same scalar residual | `root: Float[D]`, `evaluations`, `bracket: Tensor<[2], Float[D]>` |
| `num_least_squares` | initial parameter vector, residual tolerance, gradient tolerance, step tolerance, initial damping, iteration budget, evaluation budget | `Tensor<1, Float[D]> -> Tensor<1, Float[E]>` | `x: Tensor<1, Float[D]>`, `residual_norm: Float[E]`, `iterations`, `evaluations`, `jacobian_evaluations`, `accepted_steps`, `rejected_steps`, `converged`, `status` |
| `num_ode_dopri5` | initial time, final time, state vector, absolute state tolerance, relative tolerance, maximal time step, attempt budget | `(Float[D], Tensor<1, Float[E]>) -> Tensor<1, Float[E/D]>` | `times: Tensor<1, Float[D]>`, `states: Tensor<2, Float[E]>`, `evaluations`, `rejected` |
| `num_ode_rosenbrock23` | same IVP arguments | same vector RHS | same IVP result |
| `num_ode_radau5` | same IVP arguments | same vector RHS | same IVP result |
| `num_ode_bdf` | same IVP arguments | same vector RHS | same IVP result |

The table's numeric coefficients are finite floating-point values. Linear
quantities are converted to coherent coefficients before entering a solver;
affine points are rejected. Domain, state and derivative dimensions are checked
against the actual callback signature, independently of the result type a host
later requests. An exact zero absolute tolerance contributes no absolute error
and is dimension-polymorphic. Relative and absolute tolerances are nonnegative
and cannot both vanish. ODE maximal steps are positive and finite at this ABI;
the initial step is chosen automatically within the requested interval.

`num_least_squares` is damped nonlinear least squares (Levenberg–Marquardt
style) over a scoped residual callback. The parameter and residual vectors have
independent dimensions `D` and `E`; the residual tolerance has dimension `E`, the
gradient tolerance, step tolerance and damping are dimensionless, and the
parameter vector must be nonempty. The Jacobian is formed by finite differences
of the callback (an analytic Jacobian is available only through the Rust kernel
`kernels::rootfind::least_squares`). `status` is one of `residual_converged`,
`gradient_converged`, `iteration_limit`, `evaluation_limit` or `stagnated`, and
`converged` is true only for the first two.

The state vector of an ODE operator must be nonempty, and every derivative has
the same width. Concrete callback extents, when present in its signature, are
checked before executing the host, and every returned tensor is checked for
rank, shape and storage agreement, width and physical dimension. The state result
stores one row per accepted time point. All four methods support reverse time.
Separate native operators and Rust solver APIs expose events, mass matrices, DAE
methods and dense output.

`num_ode_rk4_adaptive` and the other adaptive geometric methods accept
`atol = 0.0` for relative-only control with positive `rtol`. If a rejected step
cannot be refined within `h_min`, the solver reports nonconvergence even when
the minimum step spans the whole interval. Host callbacks for these methods,
the adaptive DAE solvers and `num_dde_constant_adaptive` may leave the output
vector length unspecified. The solver checks each returned length against the
corresponding initial state or algebraic vector.

For `num_analysis_integrate_adaptive_scaled`, the normalized parameter vector
may mix integers and floats. For example, `[0, pi, 1e-9]` with a numeric value
of `pi` gives the same interval and tolerance as `[0.0, pi, 1e-9]`. Each cell
must be finite and dimensionless. Physical units belong on the reference scales.

The first host or callback-result conversion error propagates unchanged,
including `OpError::HostDiagnostic`'s code. Once it fails, the operation never
invokes the host again. ODE adapters also stop adaptive retries through an
internal cancellation check, which does not unwind through host code.
`evaluations` counts actual host callback invocations. A root result does not
evaluate its residual once more just to populate a report. Brent's budget counts
iterations after endpoint samples; ODE budgets count attempted steps, including
rejected ones. Exhaustion is an explicit `NotReduced` error, and quadrature
retains its explicit `converged` result.

The quadrature and ODE estimators are heuristic floating-point error estimates.
Brent requires a bracketed sign change or an endpoint root; its tolerance is in
the domain's units and makes no promise about residual magnitude.
`num_brent_with_bracket` returns the final endpoints in ascending order, and an
exact zero returns the same coordinate twice.

`num_native_hessian_diagonal_scaled` takes a measured point, positive coordinate
and output references, an evaluation budget and a scalar callback. The
`num_native_hessian_diagonal_with_steps_scaled` variant takes one positive step
per coordinate before the callback. For a callback from coordinate dimension `D`
to scalar dimension `E`, each diagonal element has dimension `E/D²`. The Laplacian
sums these diagonal values and uses the same sample pairs.

### Shared contracts

`numerical_callbacks::common::CallbackRun` owns first-error preservation and
observable invocation counts for all adapters. Registration supplies the same
stateful and diverging effects, session-bound threading and interpreter backend
metadata to each operator. There is no symbolic rewrite, scalar JIT, GPU or C
function-pointer interpretation for these host handles.

`tools/rssn-api-gen` in structured mode generates record codecs from public Rust
structs. An exhaustive typed destructuring pattern makes a source field change a
compilation error until its policy is reviewed. The quadrature `Integral` record
and the SVD record each derive their manifest field types and runtime dimensional
decoration from one generated field policy. Generated codec availability and
callable export coverage are reported separately: a record layout by itself does
not establish its solver's dimensional contract.

## Adaptive spectral quadrature in Rust

For finite integrands on closed intervals, `kernels::quadrature::integrate_hp`
chooses between doubling the Clenshaw–Curtis degree and bisecting each
selected panel. `integrate_hp_par` evaluates new nodes across multiple panels
concurrently, then computes their transforms in parallel. A pure callback
gives the same report in either mode.
The dynamic `num_integrate` operator keeps its Gauss–Kronrod contract.

```rust
use rssn::kernels::quadrature::{HpError, HpStop, integrate_hp};

let report = integrate_hp(f64::exp, -1.0, 1.0, 1e-12, 1e-12, 256)?;
assert_eq!(report.stop, HpStop::Converged);
assert!((report.integral.value - 2.0 * 1.0_f64.sinh()).abs() < 1e-12);
# Ok::<(), HpError>(())
```

On the reference interval, let $P_n = \sum_{j=0}^n c_j T_j$ interpolate
the Lobatto samples. At even nodes $T_j = T_{n-j}$, so

$$P_n - P_{n/2} = \sum_{j>n/2} c_j (T_j - T_{n-j}).$$

One cosine transform gives the difference in integrals and the RMS of this
polynomial under $dt/(\pi\sqrt{1-t^2})$. Folding again supplies the RMS for
the preceding pair of grids. Two probes at $t=\pm1/3$ detect some modes
that alias on both grids. For example, $T_{32}$ looks constant at every
degree-16 node. The solver compares the larger of the current RMS and the
maximum probe residual with the preceding RMS. A fourfold drop suggests
smooth decay and a fourfold increase suggests aliasing. Either favours
degree doubling up to 128. Other unresolved panels are bisected.

The initial grid uses 19 calls. Raising degree $n$ to $2n$ costs $n$ calls.
Each split costs 32 calls, since both endpoints, the midpoint and the two
probes pass to the children. The left probe becomes the right probe of the
left child, and conversely. The budget counts calls, including both endpoints
on a nonempty interval. Reversing the bounds changes the sign of the value.

Use `integrate_hp_breakpoints` or `integrate_hp_breakpoints_par` for known
jumps. Supply strictly increasing interior breakpoints in either orientation.
The callback `f(x, side)` gives finite one-sided limits at each breakpoint
(`HpSide::FromLeft` and `HpSide::FromRight`), inward limits at the domain
endpoints and `HpSide::Interior` values elsewhere. Each initial panel costs
19 calls. Its two limits at a shared breakpoint count separately.

The priority queue orders panels by descending indicator, breaking ties by
stable leaf index. Each batch freezes the shortest prefix whose indicators
cover the current excess over tolerance, limited by the remaining budget
and a width of 32. The solver commits results in that order to a pairwise
reduction tree. `refinement_batches` and `peak_batch_panels` count adaptive
batches and the most parent panels selected together.

Each panel uses the largest of the absolute integral difference, the RMS and
probe residual scaled by panel width, and a roundoff floor. Convergence means
their sum over the partition meets `max(abs_tol, rel_tol * |value|)`. This
heuristic can miss features between samples. `HpStop` distinguishes a spent
budget, roundoff and grid collapse. Invalid initial grids, nonfinite data and
host cancellation return `HpError`.
[Implementation and tests](../src/kernels/quadrature/hp.rs)

## Dimension-adaptive sparse cubature in Rust

For a smooth function on a box with a few dominant axes or mixed interactions,
use `kernels::quadrature::cubature_smolyak` or `cubature_smolyak_par`. Both
accept a callback on a coordinate slice, two finite bound slices, absolute
and relative tolerances and a global evaluation limit. Each reversed axis
changes the sign. Any zero-width axis gives zero without sampling.

Let $U_0$ be the midpoint rule, $U_{-1}=0$ and $U_\ell$ the normalized
Clenshaw–Curtis rule of degree $2^\ell$ for $\ell>0$. For a downward-closed
set $I$ the solver computes

$$A(I)=\sum_{i\in I}\bigotimes_{j=1}^d (U_{i_j}-U_{i_j-1}).$$

Two additional channels use Lobatto interpolation at fixed off-grid points
in the same formula. The initial grid includes every index of total level
at most two. Including the two probe evaluations costs $2d^2+2d+3$ calls.
A mixed term such as $x^2y^2z^2$ vanishes on that entire initial grid on
$[-1,1]^3$. Disagreement between the actual and predicted probe values
forces further exploration even when all current surpluses vanish.

Each node belongs to the first level at which it appears on each axis.
These level tuples and local ordinals index the cache. Each new tensor
therefore needs only $\prod_j m_{i_j}$ samples with $m_0=1$, $m_1=2$ and
$m_\ell=2^{\ell-1}$ for $\ell\ge2$. The priority is the largest absolute
channel contribution per new sample. The solver promotes comparable
priorities together, admits a new index only after all immediate predecessors
have been promoted and reserves the full expansion before sampling. The
parallel path evaluates the new samples and independent tensor sums in two
stages. Ordered double-double accumulation keeps the reduction reproducible.

`SmolyakReport` gives the highest level per axis and the number of tensor
differences. The error indicator is the maximum of the sum of maximal-index
indicators, the largest probe residual and a roundoff floor, all in integral
units. The convergence threshold is `max(abs_tol, rel_tol * |value|)` for the signed total.
A feature missed by the grid and both probes can still escape detection.
Dense high-order interactions can exhaust the sample budget. Inspect
`SmolyakStop` before using the result.
[Implementation and tests](../src/kernels/quadrature/smolyak.rs)

## Reusing a linearization for higher derivatives

`krylov_ext::fgcrot` retains solution directions across related systems, rebuilds their images with the current operator and recomputes the original residual on restart and predicted convergence. The linear operator must stay fixed within each solve. The right preconditioner can vary. For mixed derivatives of implicit equations, `implicit_taylor_vjp` shares one linearization between the primal and adjoint solves. [Coefficient layout and assumptions](LOCAL_EXPANSIONS.md)

## Oscillatory and symbolic integrals

| Input | Method and result |
|---|---|
| Repeated amplitudes on one interval with a fixed phase, frequency and endpoints | `LevinPlan` prepares weights for reuse. Pass an amplitude or samples in node order. Slow phases use Gauss–Legendre quadrature. `levin_adaptive` compares at least two rules, starting at eight points, and requires a finite positive tolerance and a maximum of at least nine points. [1D tests](../tests/levin_plan.rs) |
| Stationary phase, coupled oscillators or several amplitudes sharing a generator | `levin_stationary` allows phase derivatives to cross zero. `levin_bessel_j01` combines J₀ and J₁. `levin_system_batch` shares a truncated SVD per panel. Split at generator denominator zeros. The independent defect samples can miss narrow features. [Error model](../src/kernels/oscillatory/system.rs) |
| Smooth complex amplitude and phase on an oriented rectangle | The Rust `levin_2d` callback supplies the angle and both partial derivatives. Fiber solves, boundary quadrature and subdivision support nonseparable phases with stationary points. The returned error is a refinement estimate. [2D tests](../tests/levin_2d.rs) |
| A polynomial in $z$ with coefficients in $\mathbb{Q}(t,y)$, where $y^2=q(t)$ | Rust `Session::reduce_abelian` returns $F=D(G)+R$ for $D(z)=1$, $D(t)=y$, $D(y)=q'(t)/2$ and a square-free rational polynomial $q$ of degree at least three. `Exact` certifies $G$ as a primitive. `NonElementary` certifies an obstruction to an elementary primitive. `NoRationalPrimitive` leaves elementary extensions open. [Symbolic tests](../tests/abelian_reduction.rs) |

## Parallel ODE solvers in Rust

For a smooth nonstiff initial-value problem, use
[`ode::extrapolation`](../src/kernels/ode/extrapolation.rs) to parallelize
the independent grids of one step. If you need states at a prescribed
sequence of times and the fine solves are expensive, use
[`ode::parareal`](../src/kernels/ode/parareal.rs) to parallelize time slices.
Both accept a deterministic, thread-safe Rust callback that writes every
derivative component. The dynamic `num_ode_*` operators retain their
existing contracts.

```rust
use rssn::kernels::ode::{extrapolation, parareal};

let rhs = |_: f64, y: &[f64], dy: &mut [f64]| dy[0] = -y[0];
let fine = extrapolation::ExtrapolationOptions {
    max_evaluations: 100_000,
    ..extrapolation::ExtrapolationOptions::default()
};
let end = extrapolation::solve_final(rhs, &[1.0], (0.0, 1.0), &fine)?;
assert!((end.state[0] - (-1.0_f64).exp()).abs() < 1e-8);

let options = parareal::PararealOptions {
    fine,
    acceleration: Some(parareal::SecantOptions { memory: 2, max_gain: 1.0 }),
    max_evaluations: 500_000,
    ..parareal::PararealOptions::default()
};
let times = [0.0, 0.3, 0.7, 1.0];
let run = parareal::solve(rhs, &[1.0], &times, &options)?;
assert_eq!(run.trajectory.t.as_slice(), &times);
assert!((run.trajectory.last()[0] - (-1.0_f64).exp()).abs() < 1e-8);
# Ok::<(), Box<dyn std::error::Error>>(())
```

### Step and order control

`extrapolation::solve` saves the accepted trajectory, orders and local
error ratios. `solve_final` uses the same steps and retains the endpoint
and aggregate diagnostics in $O(nk)$ space for state dimension $n$ and
maximum order $2k$. Choose even `min_order` and `max_order` between 4 and
20. Setting them equal fixes the order.

For a trial of order $2k$, take the first $k$ even grid sizes from
$(2,4,6,8,10,14,18,26,34,46)$. Extrapolating the smoothed modified-midpoint
endpoints $M_i$ in $m_i^{-2}$ to zero gives

$$T_k=\sum_{i=1}^{k}w_i M_i,\qquad
w_i=\prod_{j\ne i}\frac{m_i^2}{m_i^2-m_j^2}.$$

Every prefix satisfies $\sum_i|w_i|\le16$, so perturbations of the grid
endpoints contribute at most $16\max_i\|\delta M_i\|_\infty$ to the exact
linear combination. This conditioning bound excludes truncation error.
The solver uses double-double accumulation. It accepts a step when the
RMS of the components of $T_k-T_{k-1}$, scaled by
`atol + rtol * max(abs(start), abs(T_k))`, is at most one. A zero scale
requires zero discrepancy. For a smooth RHS this difference is locally
$O(h^{2k-1})$. It can miss unresolved oscillations. Limit `ode.hmax` to resolve the forcing, split at known
discontinuities and use an implicit solver for stiff problems.

The order controller compares projected progress against the geometric
mean of work $1+\sum_i m_i$ and critical path $1+\max_i m_i$, measured
in RHS calls. A retry reuses the initial slope. `ode.max_steps` counts
attempts. `max_evaluations` covers the optional startup probe and rejected
trials. Each batch must fit before it starts. `OdeError::StepLimit`
covers budget exhaustion and unrepresentable substeps. An incomplete
or nonfinite derivative returns `OdeError::NonFinite`.

### Time slices and convergence

Supply at least two finite, strictly increasing or decreasing boundaries.
The fine map $F_i$ restarts `solve_final` on slice $i$. The coarse map
$G_i$ takes `coarse_steps` uniform RK4 steps. Workers evaluate changed
slices with inner grid parallelism disabled. After coarse initialization,
the classical sequential correction is

$$U_{i+1}^{p+1}=F_i(U_i^p)+G_i(U_i^{p+1})-G_i(U_i^p).$$

The optional [multisecant model](../src/kernels/ode/parareal/secant.rs)
adds $B_i(U_i^{p+1}-U_i^p)$. It fits $B_i=YS^+$ to recent input
differences $S$ and corresponding differences $Y$ of $F_i-G_i$ using
two-pass orthogonalization. It discards unresolved, dependent or
excessive-gain directions. `max_gain` limits the fitted Frobenius norm.
The model retains at most `min(memory, state_dimension)` samples per
active slice. The last endpoint comes directly from the last fine solve.

With the default `Convergence::Exact`, the result agrees bitwise with a
serial composition of fine solves on **the same grid**. An uninterrupted
adaptive solve can take different steps. Each correction locks at least
one additional exact slice, so $N$ slices need at most $N$ verification
sweeps if the propagators succeed and budgets permit. Speedup requires
few sweeps and a stable, inexpensive coarse predictor.

For earlier termination, `Convergence::Transport { gain, atol, rtol }`
requires a finite nonnegative upper bound $L$ on the infinity-norm
Lipschitz constants of the **numerical fine maps**. The adaptive solver
can change steps, so a bound on the continuous flow alone can be
insufficient. For the evaluated interfaces $U_i$ and serial fine
composition $V_i$, the triangle inequality gives

$$d_0=0,\qquad \|U_{i+1}-V_{i+1}\|_\infty\le d_{i+1}
=Ld_i+\|F_i(U_i)-U_{i+1}\|_\infty.$$

Every $d_i$ must fit `atol + rtol * norm_inf(U_i)`, including propagation
through the last slice. The implementation rounds nonzero contributions
upward and allowances downward. This conditional estimate excludes
fine-solver discretization error. The verification criterion is unchanged by
multisecant acceleration.

Fine budgets restart for each slice solve. `PararealOptions::max_evaluations`
covers **all** coarse and fine calls across sweeps. `nfev` includes
`coarse_evaluations`. Each `Sweep` reports fresh fine work, its largest
single-slice call count, exact prefix and worst interface defect. Exhausting
the aggregate budget returns `EvaluationLimit`. Exhausting `max_iterations`
returns `IterationLimit` with the last sweep diagnostics.
[Time-slice tests](../src/kernels/ode/parareal/tests.rs)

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

## Vectors, polynomials, dense and sparse linear algebra

`num_vector_axpy(alpha, x, y)` computes `alpha*x + y`; each scaled increment must
have the same dimension as its destination. `num_vector_axpby` scales both
vectors and requires the two products to share a dimension. Both calls return an
owned vector.

```python
import rssn

with rssn.Session() as session:
    updated = session.call_value("num_vector_axpy", 2.0, [1.0, 3.0], [5.0, 7.0])
    print([x.float() for x in updated])  # [7.0, 13.0]
```

The Hadamard product and outer product multiply the input dimensions, and
`num_vector_hadamard_div` divides them. The fixed-block Euclidean norm and
inclusive prefix sum retain the input dimension, and `num_par_dot_fixed` returns
the product dimension over the common prefix. In the fixed-block operators the
block size determines the floating-point grouping and `grain` sets the threshold
for parallel work; keep the block size fixed when comparing results across worker
counts.

Use `num_dense_solve_spd_tridiagonal(diag, off, rhs)` for a symmetric
positive-definite tridiagonal system and
`num_dense_solve_tridiagonal(sub, diag, sup, rhs)` for a general one with nonzero
elimination pivots. Both take linear time and storage in the system size. `diag`
and `rhs` have length `n`, the off-diagonals have length `max(n - 1, 0)`, the
diagonals share one dimension, and the solution has the right-hand-side dimension
divided by the matrix dimension. The general solver uses the Thomas algorithm
without pivoting; for a nonsingular system that needs a pivot, use
`num_dense_solve` with a full matrix.

A structural CSR record contains `rows`, `cols`, `indptr`, `indices` and `values`,
with zero-based column indices that increase strictly within each row.
`num_csr_transpose` preserves the dimension of stored values, while
`num_csr_matmul_sparse` and `num_csr_matmul_dense` multiply the dimensions of both
inputs. `num_csr_lsqr(matrix, rhs, damping, tolerance, max_iterations)` solves
rectangular least squares: the damping coefficient carries the same dimension as
the stored entries, the solution has RHS dimensions divided by the matrix entry
dimension, and the result contains the solution, the unaugmented relative
residual, the iteration count and the convergence flag. A least-squares optimum
can have a nonzero residual.

`num_sqp_solve(initial, shape, tolerance, trust_radius, max_iterations,
max_evaluations, evaluate, hessian)` solves a normalized nonlinear program with
typed callbacks. The evaluation packet holds the objective, gradient, constraints
and sparse Jacobian at one point. The Hessian callback receives the point and both
multiplier vectors and returns the upper triangle of the Lagrangian Hessian.
Sparse entry records contain zero-based `rows`, `columns` and `values` tensors.
Equality constraint rows precede inequalities in the form `g(x) <= 0`.

Normalize decision variables, the objective and constraint functions before
building these callbacks. The solver calls the evaluation callback once per
consecutive point and shares the work budget across evaluation and Hessian calls.
It reports the final point, multipliers, KKT residual, convergence and callback
counts. The `num_sqp_oracle_*` operators inspect each typed oracle component
before solving. The interface accepts up to 128 coordinates and 128 constraints
with up to 16,384 triplets per sparse record.

A portable polynomial stores descending coefficients in the normalized coordinate
`x / coordinate_scale`. Fit the model once and pass it back to the kernel to
evaluate a vector of coordinates in a single call; sample order is preserved.

```python
import rssn

with rssn.Session() as session:
    model = session.call_value(
        "num_polynomial_model_interpolate_lagrange", [0.0, 2.0, 4.0], [1.0, 5.0, 17.0], 2.0
    )
    values = session.call_value("num_polynomial_model_eval_batch", model, [3.0, 1.0])
    print([v.float() for v in values])  # [10.0, 2.0]
```

For measured data the positive scale and the query coordinates share the units of
the fitted axis, and the predictions carry the units of the ordinates. A model
built with `num_polynomial_model_from_roots` is monic in the normalized
coordinate. To chain two models, pass the outer model first to
`num_polynomial_model_compose`; its coordinate dimension must match the inner
model's ordinate dimension.

`kernels::lowrank::interpolative_decomposition` runs truncated column-pivoted QR
to approximate a matrix using its original columns and a dimensionless
coefficient matrix. The actual rank can fall below the requested maximum on
rank-deficient input. `num_linear_interpolative_decomposition` accepts a native
matrix handle and returns the selected column indices and the coefficients in
original column order.

### Shifted powers, logarithms and traces

The Rust module [`kernels::matfun::stieltjes`](../src/kernels/matfun/stieltjes.rs) uses one Lanczos projection of a matrix-free real symmetric operator for all requested shifts and functions. Use `actions` for $f(A+sI)b$, `quadratic_forms` for $b^T f(A+sI)b$, and `traces` for shared random probes. Taking `Function::Log` in the last call estimates the log determinant. Powers range from −1 to 1. Supply $A\succeq aI$ with $a\ge0$, $s\ge0$ and $a+s>0$. Replay mode trades a second operator pass for linear vector storage and requires a reproducible callback.

For the projected tridiagonal $B=T+sI$ and shifted solve residual norm $r$, put $d=1/(k\operatorname{tr}(B^{-1}))$. In exact arithmetic the projection error is bounded by $r^k d |f[a+s,d]|$, using the divided difference, with $k=1$ for actions or 2 for quadratic forms. Roundoff and loss of orthogonality are outside this bound. Trace estimation also requires an upper spectral bound and reports sampling and projection radii separately. With independent random signs and valid bounds, each tail for each of $q$ targets at checkpoint $j\ge1$ spends $\delta/(2qj(j+1))$ of the probability budget. Inspect `converged` when the probe limit is reached.

## Special functions and certified arithmetic

Pass one rank-one Float tensor to `num_special_gamma_batch` and read back a tensor
in the same order; the kernel uses its parallel execution policy for larger
inputs. The log-gamma, digamma, error function, complementary error function and
Bessel variants share this interface.

```python
import rssn

with rssn.Session() as session:
    result = session.call_value("num_special_gamma_batch", [1.0, 2.0, 3.0, 4.0])
    print([item.float() for item in result])  # [1.0, 1.0, 2.0, 6.0]
```

Inputs and outputs are dimensionless. The value ABI reports a domain error when
the scalar kernel produces a nonfinite value, as it does at a gamma pole.

### Real arguments and analytic continuation

`num_sinc(x)` uses the normalized convention `sin(πx)/(πx)`. Its values at
zero and one are 1 and 0, respectively. For floating-point inputs,
`legendre(n, x)`, `chebyshevt(n, x)` and `chebyshevu(n, x)` use three-term
recurrences. Bind `x` before numeric evaluation to preserve this behavior
near the endpoints. Expanding high-degree polynomials into monomials can
lose significant digits there.

`besseli(n, x)` for integer `n` uses a power series, a scaled expansion or
backward recurrence according to the order and argument. For example,
`besseli(50, 0.5)` is approximately `2.596915260602652e-95`. Orders outside
the signed 32-bit range use the large-order Debye expansion. Use the Rust
kernel `bessel_in_log_abs` for standard integer orders when the magnitude
falls outside the floating-point range.

For negative real arguments, `zeta(s)` applies the functional equation
below or at `-1/2` and combines the gamma and power factors in log space.
The negative even integers give exact zeros. The pole is at precisely
`s = 1`. For example, `zeta(-201)` is about `-1.8568690810125945e216`
in floating-point arithmetic.

For positive real `q`, the real and complex Hurwitz kernels share the
same real-axis evaluation. Near the origin in `q`, the continuation uses
a Taylor series about one for moderate negative noninteger orders and a
Fourier expansion for `s <= -6`. The tail estimate accounts for every
remaining harmonic, including those after a zero summand. For example,
`hurwitz_zeta(-12.5, 0.5)` is about `0.04056796288289077`.

For negative noninteger `q`, the kernels reflect the entire negative
prefix in one step. With noninteger `s`, the real kernel returns NaN.
The complex kernel uses the sign of the imaginary zero of `q` to choose
the side of the cut. For `q = -1.25 ± 0i` and `s = -12.5`, the imaginary
part is approximately `±16.26953585652365`. The real kernel rejects
nonpositive integer `q` and orders below `-10000`. These are floating-point
estimates. [Reference cases and host calls](../tests/special_continuation.rs)
exercise the continuation, branch choices and large shifts.

### Extreme inputs

For extreme special-function inputs, the following variants preserve the
quantity of interest:

- `hyp2f1_cplx` evaluates the convergent positive-real Gauss value at one without
  intermediate Gamma overflow. [NIST DLMF §15.4.20](https://dlmf.nist.gov/15.4.E20)
- `ln_bessel_k` returns the logarithm of the modified Bessel function of the
  second kind for real order. A centered, scaled integral keeps the logarithm
  available when the ordinary function underflows or overflows.
  [NIST DLMF §10.32.9](https://dlmf.nist.gov/10.32.E9)
- The exact Chebyshev functions compute degrees by binary doubling and preserve
  the rational values at periodic arguments. `chebyshev_tu_mod` computes both
  residues with full-width `u64` degree and modulus.
  [NIST DLMF §18.5](https://dlmf.nist.gov/18.5)

### Hyperbolic charts and elliptic functions

Use `num_uhp_to_disk` and `num_disk_to_uhp` to move complex points between the
open upper half-plane and the open Poincaré disk. The distance operators
`num_uhp_distance` and `num_poincare_disk_distance` measure the same geodesic
length in curvature −1 coordinates; the half-plane points `i` and `4i`, for
example, are separated by `ln(4)`. Each input and the result are dimensionless.
Boundary points and chart images that round outside the open target chart return
a domain error.

The Weierstrass derivative `num_weierstrass_p_prime_complex(z, omega1, omega2)`
takes two complex half-periods; the fundamental periods are `2 * omega1` and
`2 * omega2`. Evaluate the associated named fields `g2` and `g3` with
`num_weierstrass_invariants_complex(omega1, omega2)`. These calls require a finite
non-collinear pair, the derivative rejects lattice poles, and the calculation uses
binary64: a nonfinite result from the underlying theta evaluation returns a domain
error.

### Certified real functions

`num_mp_real_sin`, `num_mp_real_cos` and `num_mp_real_tan` enclose the
trigonometric values of an exact dyadic angle in radians, with a maximum supported
magnitude of 2^20 radians. Use `num_mp_real_sin_cos` for both sine and cosine with
one argument reduction, and the matching `num_mp_ball_*` operators for a closed
angle interval whose midpoint lies in the supported range. Tangent returns a
domain error when the computed cosine enclosure includes zero.

`num_mp_real_sinh`, `num_mp_real_cosh` and `num_mp_real_tanh` return outward
dyadic enclosures for exact real inputs, and their `num_mp_ball_*` variants accept
closed intervals. The cosine variant includes the minimum of one if the interval
crosses zero; the tangent preserves a finite enclosure for large finite inputs as
the function approaches ±1.

`num_mp_real_atan` and `num_mp_ball_atan` enclose the inverse tangent of an exact
real value or a closed real interval. `num_mp_real_atan2(y, x, precision)`
encloses the principal angle in (-π, π]; the origin is outside its domain and the
negative real axis has angle +π. The rectangle adapter `num_mp_ball_atan2` rejects
a box containing the origin or touching the negative real axis unless the box lies
wholly on that axis, and `num_mp_complex_arg` excludes the non-positive real axis,
including boxes wholly on the cut.

`num_mp_real_asin` and `num_mp_real_acos` enclose the principal inverse sine and
cosine of exact real dyadics in [-1, 1], including both endpoints; the
`num_mp_ball_*` variants enclose closed intervals inside that domain and return
domain errors when any part of the input lies outside it. At one, inverse cosine
returns an exact zero-radius zero.

`num_mp_real_powi` and `num_mp_ball_powi` enclose powers with a signed 64-bit
integer exponent; an exponent of zero gives one, and negative powers reject base
intervals containing zero. The rational variants `num_mp_real_pow_ratio` and
`num_mp_ball_pow_ratio` accept a signed 64-bit numerator and a positive 32-bit
denominator, and a negative base requires the reduced denominator to be odd.
`num_mp_real_pow` and `num_mp_ball_pow` take dyadic exponents: a non-integer
exponent on a nonzero real base requires a positive base, and a varying interval
exponent requires a strictly positive base interval.

`num_mp_real_ln`, `num_mp_real_log2`, `num_mp_real_log10` and `num_mp_real_exp2`
return outward dyadic enclosures of exact real inputs, with `num_mp_ball_*`
variants for closed dyadic intervals. The logarithms require strictly positive
inputs, including both interval endpoints; the binary exponential preserves exact
powers of two when the input is an integer and the result is representable.
`num_mp_real_scale_decimal(value, exponent, precision)` scales a dyadic by a
signed integral power of ten and rounds the exact result once, and
`num_mp_real_scale_decimal_in` takes an explicit rounding direction.

`num_mp_real_cbrt_in(value, precision, rounding)` rounds an exact real cube root,
including negative inputs; `num_mp_real_cbrt` and `num_mp_real_hypot` give dyadic
intervals enclosing the cube root and the Euclidean norm of two exact dyadics, and
`num_mp_ball_sqrt` takes square roots of a closed interval wholly in the
nonnegative reals. `num_mp_real_limits()` reports the supported bit precision and
binary exponent range, and `num_mp_real_rounding_mode(rounding)` gives the
canonical spelling of a supported mode.

`num_mp_real_const_named(name, precision)` returns a certified nearest-even dyadic
for a mathematical constant; the names are `pi`, `tau`, `e`, `ln2`, `sqrt2` and
`phi`. Use `num_mp_real_const_enclose` to retain an outward interval.
`num_mp_real_const_pi_scaled(bits)` returns the exact integer floor of π × 2^bits
for 0 to 32,768 fractional bits. The name catalogs report exactly which constants
and expression functions the multiprecision parser accepts.

### Exact multiprecision values

`num_mp_real_round(mantissa, exponent, precision, mode)` returns a dimensionless
record `{mantissa, exponent, precision}` of exact integers with value
`mantissa * 2^exponent`; a nonzero mantissa has exactly `precision` bits in
magnitude, and zero has exponent zero and keeps the requested precision. Choose 1
to 32,768 bits of precision; the constructor accepts input mantissas up to 65,536
bits, input and normalized exponents have magnitude at most 262,144, and the
rounding modes are `nearest` (ties to even), `zero`, `away`, `up` and `down`.

`num_mp_real_exp(value, precision)` takes an exact dyadic and
`num_mp_ball_exp(interval, precision)` a closed dyadic interval; both return a
dimensionless dyadic ball encompassing the result, with the midpoint at the
requested bit precision and a radius covering rounding and series error.
Exponents outside the supported range give a domain error.

`num_mp_real_zero` and `num_mp_real_one` give constants at a specified precision.
`num_mp_real_from_i64` rounds a signed 64-bit integer to nearest-even;
`num_mp_real_from_bigint` also accepts wider integers and an explicit rounding
mode; `num_mp_real_from_f64` rounds a finite binary64 input to the requested
precision, representing both signed zeros as the same dyadic zero.
`num_mp_real_to_f64` rounds directly to binary64 with ties to even, preserves
subnormals and signed underflow to zero, and reports overflow as a domain error.
`num_mp_real_sign` returns -1, 0 or 1 from the exact mantissa.

`num_mp_real_compare(left, right)` returns -1, 0 or 1 for exact order across
precisions. `num_mp_real_add`, `num_mp_real_sub`, `num_mp_real_mul` and
`num_mp_real_div` accept `(left, right, precision, mode)` and round the exact
result once; division rejects a zero divisor. Keep the record fields as integers
when passing a result back through the value API.

`num_mp_ball_add`, `num_mp_ball_sub`, `num_mp_ball_mul` and `num_mp_ball_div`
accept `(left, right, precision)` and enclose the sums, differences, products and
quotients of two closed intervals written as `{midpoint, radius}`, both exact
dyadic records with a nonnegative radius. The record denotes
`[midpoint - radius, midpoint + radius]`, the requested precision sets the
midpoint precision, and the radius may use a different precision to preserve the
enclosure. The divisor interval must exclude zero, including at its endpoints, and
exponents outside the representable range give a domain error.

A complex rectangle is a dimensionless record `{real, imag}` whose two fields are
closed dyadic intervals. Use `num_mp_complex_new` to combine two intervals,
`num_mp_complex_point` for exact coordinates, or `num_mp_complex_from_real` to
lift an interval with zero imaginary part. Addition, subtraction, multiplication,
division, reciprocal, squared magnitude and signed integer power use the same
precision range as real interval arithmetic; squared magnitude returns a dyadic
interval, and division, reciprocal and negative powers report a domain error when
the divisor enclosure includes the origin.

`num_mp_decimal_from_text(text, precision)` rounds a decimal literal directly to a
dyadic with ties to even, and the `from_text_in` variant takes a rounding mode.
`num_mp_decimal_to_text(value, digits)` formats an exact dyadic, with `to_text_in`
for directed formatting. Digit arguments accept 1 to 10,000 significant digits.
The decimal parse and enclosure routes accept up to 100,000 bytes and a signed
decimal scale within ±100,000 before removing trailing zeros; a result outside the
binary exponent range gives a domain error.

`num_mp_decimal_enclose` returns a dyadic ball containing the exact input, and
`num_mp_decimal_format_ball` returns text when both endpoints round to the same
result. The text-only `num_mp_decimal_round_text` accepts a decimal scale within
±40,000 and rounds without a binary conversion.

### Certified complex functions

`num_mp_complex_abs(value, precision)` returns a closed dyadic interval for the
modulus of a complex rectangle. `num_mp_complex_exp` returns a rectangle enclosing
the exponential when the imaginary midpoint is within ±2^20 radians, and
`num_mp_complex_ln` returns a rectangle enclosing the principal logarithm and
rejects an input that touches the non-positive real axis. Arithmetic outside the
exponent or precision limits returns an error.

The circular operators `num_mp_complex_sin`, `num_mp_complex_cos` and
`num_mp_complex_tan` and their hyperbolic counterparts `num_mp_complex_sinh`,
`num_mp_complex_cosh` and `num_mp_complex_tanh` also take and return dyadic
rectangles. The circular operators reduce the real midpoint and the hyperbolic
operators the imaginary midpoint, with angle reductions supporting ±2^20 radians.
Tangents return a domain error when the computed denominator rectangle includes
zero. On the imaginary axis for tangent and the real axis for hyperbolic tangent,
the bounded real hyperbolic tangent route handles large finite inputs.

`num_mp_complex_sqrt` encloses the principal root, with positive imaginary part on
the negative real axis; an input rectangle that straddles the cut may enclose
roots with both signs of the imaginary part. `num_mp_complex_pow` takes a base and
an exponent rectangle: a point exponent that is an exact real integer uses the
signed 64-bit integer route, including zero, while the general case computes the
principal value via the certified logarithm and exponential, requiring a base that
avoids the non-positive real axis and respecting the exponential angle range.

The `num_mp_complex_{asin,acos,atan,asinh,acosh,atanh}` operators enclose
principal inverse functions of dimensionless dyadic rectangles. Asin and acos
include both endpoints for real intervals in [-1, 1], and asinh includes the
corresponding imaginary endpoints. Acosh includes the point 1 and rejects
rectangles that meet the real axis below 1. Atan and atanh reject rectangles that
meet their respective imaginary and real cuts, including their branch points.
Operations return a domain error when an intermediate enclosure reaches a
singularity or exceeds the exponent range.

Use `num_mp_expression_enclose(text, precision)` when you need an exact dyadic
midpoint and outward radius from the bounded arithmetic parser; the precision
argument is a bit count. For example, `sqrt(81) + hypot(3, 4) + cbrt(-8)` encloses
the exact value 12. Invalid syntax, unsafe operand intervals and out-of-range
exponents return domain errors.

`num_mp_ball_lipschitz(interval, mapped_midpoint, bound, precision)` propagates
the input radius through a supplied nonnegative Lipschitz bound and encloses
rounding of the mapped midpoint; the caller supplies the exact image of the input
midpoint and a bound that holds throughout the interval.

The typed `num_mp_complex_erf` and `num_mp_complex_erfc` operators enclose the
image of a closed dimensionless dyadic rectangle. The Taylor series uses a uniform
geometric remainder bound. In the right sector `Re(z) >= |Im(z)|`, the
complementary function can use the first-omitted-term bound for the asymptotic
expansion to retain the small positive-real tail. Very wide inputs or insufficient
series budgets produce domain errors. See [DLMF §7.6](https://dlmf.nist.gov/7.6)
and [DLMF §7.12](https://dlmf.nist.gov/7.12).

`num_mp_complex_bessel_j(value, order, precision)` encloses principal Bessel J
over dyadic rectangles in both arguments. Exact signed integer orders of magnitude
at most 512 admit either side of the negative real axis. General orders require a
nonnegative real part throughout the order rectangle, at most 512 requested bits,
and an argument disjoint from the non-positive real cut. At the exact origin, zero
order gives one and orders with strictly positive real part or nonzero exact
integer order give zero. All other arguments must satisfy
`abs(Re(value)) + abs(Im(value)) <= 256` throughout their rectangle. Use the
returned radius to check how operand uncertainty affects the result. The
power-series tail and Stirling normalization use outward bounds from
[DLMF §10.2](https://dlmf.nist.gov/10.2#E2) and
[DLMF §5.11](https://dlmf.nist.gov/5.11.ii).

The typed gamma family uses the same certified Stirling expansion as Bessel J.
`num_mp_complex_gamma` and `num_mp_complex_digamma` accept dyadic rectangles that
avoid the non-positive integer poles. `num_mp_complex_log_gamma` instead uses the
analytic continuation, real on positive arguments and excluding the entire
non-positive real axis. All three accept at most 1024 requested bits, an exhausted
recurrence budget returns an error, and gamma of a supported positive integer uses
the exact factorial before outward rounding.

The typed zeta and polylogarithm operators return outward dyadic enclosures. Use
`num_mp_complex_riemann_zeta(order, precision)` with a rectangle excluding the pole
at one: the bounded Euler–Maclaurin path supports real parts at least -32 and
modulus at most 256, and integer orders with closed formulas, including the
negative even zeros, can use a direct route. `num_mp_complex_polylog(value, order,
precision)` requires the whole argument rectangle strictly inside the unit disk
and real order at least -256. An exhausted series budget returns an error. Both
accept up to 512 requested bits, and their certified tails use the expansions in
[DLMF §25.2](https://dlmf.nist.gov/25.2#E9) and
[DLMF §25.12](https://dlmf.nist.gov/25.12#E10).

### Verified complex disks

Complex disks use `[real, imaginary, radius]` on the last tensor axis. The
special-function operators `num_complex_disk_erf`, `num_complex_disk_gamma`,
`num_complex_disk_log_gamma` and `num_complex_disk_bessel_j` take normalized
coordinates and return an optional enclosure of the entire input disk. An
enclosure that reaches a pole, crosses a branch cut, or exceeds the supported
finite range can produce `None`.

Root certification uses `num_complex_disk_certify_root` for a scalar jet and
`num_complex_disk_certify_system` for a normalized box of up to 64 disks. Supply
enclosure callbacks for the full disk or box, including the derivative or Jacobian;
the scalar test needs two callback invocations and the system test three. The
optional result contains a certified root enclosure when the Krawczyk test
succeeds.

`num_complex_disk_certify_rouche` proves the strict inequality `|g(z)| < |f(z)|`
along a circle. Both analytic callbacks enclose their images over each
arc-covering disk. Use 4 to 4,096 arcs and a budget of at least two callback
invocations per arc. `false` means the test did not establish the inequality.

### Polynomial root clusters

[`kernels::complex_roots::count_roots_verified`](../src/kernels/complex_roots/pellet.rs) takes a nonzero polynomial of degree at most 256 in ascending order. It treats binary64 components as exact dyadics, forms $Q_0(w)=p(c+rw)$ by Gaussian integer arithmetic and encloses subsequent Graeffe steps $Q_{j+1}(w)=Q_j(\sqrt{w})Q_j(-\sqrt{w})$ with outward rounding. Strict dominance of coefficient $k$ certifies exactly $k$ roots with multiplicity inside the disk and none on the boundary. `Ok(None)` is inconclusive.

`isolate_root_clusters_verified` proposes disks using Jacobi–Aberth iterations and derivative Newton refinement. Only disjoint certified disks count toward coverage. Check `unresolved` and replay `verify` against the original coefficients. A count above one can include distinct roots. Equality of `center_multiplicity` and the count establishes coincidence at the center.

## Number theory, modular arithmetic and finite fields

The symbolic sieve operators `primes(n)` and `prime_pi(n)` accept integer bounds through 1,000,000 inclusive. The latter returns 78,498 at the upper bound. Below 2 the list is empty and the count is zero. Larger bounds leave the request unevaluated with a domain diagnostic. A symbolic bound remains pending until its value is known. When the unit group is noncyclic, as in `primitive_root(8)`, the request stays unevaluated with `rssn.diag.incompatible` because no generator exists.

Numerical vector operators under `num_finite_field_` use `Tensor<1, Int>`, accept
the full `u64` range and support any modulus of at least 2, including composite
moduli. Add, subtract, AXPY and dot product require equal vector lengths. Strict
batch inversion reports a domain error if any element is noninvertible;
`num_finite_field_batch_inverse_skip_zeros` leaves a zero in each noninvertible
position. Empty vectors are valid and an empty dot product is zero.

`num_number_theory_gcd_u128`, `num_number_theory_mul_mod_u128` and
`num_number_theory_mod_pow_u128` accept the full unsigned 128-bit range. Modular
scalar operations require positive moduli. Inputs and outputs are dimensionless
exact integers. See the [binding contract](../bindings/api/CONTRACT.md) for wide
integer cells in each host language.

`num_number_theory_extended_gcd_u64(a, b)` returns the exact record `{gcd, x, y}`
with signed Bézout coefficients, and `num_number_theory_mod_inv_u64` returns the
least nonnegative inverse for a coprime input and modulus at least two. The Jacobi
and Legendre operators distinguish an invalid denominator from the valid value
zero.

`num_number_theory_primitive_root` returns the least positive generator for a
cyclic multiplicative group of residues. `num_finite_field_primitive_root_prime`
requires a prime modulus and also accepts two.
`num_finite_field_poly_mul_ntt_mod(a, b, p)` returns the coefficient convolution
under an odd prime `p`: use the same coefficient order in both inputs, the next
power of two of a nonempty result length must divide `p - 1`, and an empty input
yields an empty tensor for a valid prime. This value operator applies the standard
native tensor size limit.

Use `num_finite_field_ntt_plan(modulus, length)` to validate an odd prime and a
power-of-two length that divides `modulus - 1`; the portable result contains
`modulus` and `length`. Pass it to `num_finite_field_ntt_transform(values, plan,
inverse)` with an equally long tensor of unsigned 64-bit coefficients. The forward
transform uses the root derived from the smallest positive generator, and the
inverse divides by the length in the field. Both calls use ordinary residues,
cached twiddles stay internal, a reconstructed plan is revalidated on use, and the
length must fit the native value budget.

`num_modular_montgomery_new(modulus)` prepares an odd unsigned 64-bit modulus
greater than one, while `num_modular_barrett_new(modulus)` also supports even
moduli; both constructors reuse the same Rust reducer throughout the lifetime of a
session-owned handle. Use the `_new_prime` constructors when you need to check
primality. Barrett supports the prime 2.

The scalar operators accept exact unsigned words and return integer residues. An
inverse or quotient returns `None` when the denominator is not coprime to the
modulus. A bad input, wrong reducer type or stale handle returns an error.
Montgomery encoded-word operations require inputs below that plan's modulus:
convert with `num_modular_montgomery_to_mont` or its 128-bit counterpart and
convert the answer back with `num_modular_montgomery_from_mont`, passing the same
plan that encoded the residues. Raw Montgomery reduction accepts a u128 below
`modulus * 2^64`, and Barrett reduction supports the full u128 range.

An immutable reducer retains a few machine words in the session's bounded
native-object storage. Keep its handle for repeated calculations and release it
with `num_native_release` when finished. Language bindings can find these methods
in the live manifest and use the same native-object ABI.

`num_harmonic(0)` returns zero. `num_ln_binomial(n, k)` evaluates the logarithm for
`0 <= k <= n` and remains available when the coefficient exceeds binary64.
`num_multinomial(n, parts)` checks that the parts sum exactly to `n` and reports
overflow as a domain error. For arbitrary-precision integer coefficients, use the
symbolic `binomial` and `multinomial` operators.

`num_inverse_beta_reg(a, b, p)` accepts finite positive shape parameters and a
probability in `[0, 1]`. Endpoint and unit-shape cases use analytic formulas. The
general case brackets the solution in binary64, with precision set by the forward
probability evaluation; an unrepresentable evaluation returns an error.

### Polynomial root bounds and the unit disk

`num_cauchy_root_bound`, `num_cauchy_sharp_root_bound` and
`num_fujiwara_root_bound` accept finite complex coefficients in ascending order.
`num_enestrom_kakeya_bounds` accepts at least two strictly positive real
coefficients and returns a record with `lower` and `upper` radii. The input
polynomial uses a dimensionless coordinate, and its coefficients may share
ordinate units, which cancel from the bounds. A bound that exceeds binary64 range
produces a domain error through the value API.

For a normalized univalent function on the unit disk, `num_koebe_growth_bounds(r)`
and `num_koebe_distortion_bounds(r)` give `lower` and `upper` bounds for the
function and derivative magnitudes, and `num_koebe_rotation_bound(r)` gives the
bound on the continuous derivative argument in radians. The dimensionless radius
must satisfy `0 <= r < 1`.

## Signals, transforms and time series

`num_signal_filtfilt(b, a, samples)` applies a digital filter in both directions
with odd reflection and steady-state initialization. The coefficient vectors `b`
and `a` are dimensionless, and the result has the original length and sample units.
Padding is limited to three times the filter order or one fewer than the number of
samples, whichever is smaller; a singleton uses the steady response of the two
passes. Empty coefficients, a zero leading denominator, an undefined steady state
and non-finite values produce domain errors.

`DwtPlan` retains the filters and boundary layout for same-length single-level
wavelet transforms; its Rust analysis and synthesis methods write to caller
buffers, and the measured manifest adapters preserve the signal dimension in both
coefficient bands.

`kernels::signal` implements orthonormal DCT-II and DST-II with their inverses
using cached FFT plans. The legacy `signal::fft` and `signal::ifft` entry points
and FFT convolution use the same plan and scratch pools as `kernels::fft`.
Multidimensional real FFTs shrink the Hermitian axis before processing the other
axes, and large independent FFT batches and STFT frames can run in parallel with
deterministic ordering.

The [real-axis transform](../src/kernels/fft/real.rs) packs even and odd samples of each length-$2m$ lane into one length-$m$ complex FFT and writes $m+1$ bins directly. Odd lengths use a full transform per lane. Workers split outer blocks or disjoint columns of a strided axis, avoiding a full complex copy of the real tensor. The inverse scales each lane independently before restoring its magnitude after normalization. For very small inputs, the forward transform scales each lane by a power of two and restores the scale after unpacking the bins.

`welch_psd` averages complete, optionally overlapping windowed frames into a
one-sided power spectral density. `welch_cross_spectrum` also returns
cross-spectral density using `conj(X) * Y` and magnitude-squared coherence;
coherence is zero in bins where either input has zero power. `inverse_stft`
reconstructs a covered interval from full STFT spectra and rejects any sample with
no nonzero window contribution. `upfirdn` applies explicit FIR taps without
materializing the upsampled signal. The typed `num_signal_welch_psd` and
`num_signal_welch_cross_spectrum` records carry separate dimensions for
frequencies, density and coherence: frequency bins use the sample rate units,
density is measured per unit frequency, and coherence is dimensionless.

Welch accumulation partitions large workloads into fixed blocks and combines
their spectra in order. `num_signal_autocovariance` centers the samples and divides
by the full sample count at every lag; `num_signal_autocorrelation` normalizes by
the zero-lag covariance, and `num_signal_partial_autocorrelation` uses the
Yule–Walker equations. All return lags `0..=max_lag`. Covariance has squared
sample units, and both forms of correlation are dimensionless.

`analytic_signal`, `hilbert` and `analytic_envelope` use periodic boundaries.
`zoom_fft` evaluates uniformly spaced frequencies in cycles per input sample via
chirp convolution; moderate transforms with matching input length, bin count and
frequency step share the convolution plan, even when the start frequency changes.
The typed `num_signal_zoom_fft` operator takes and returns a vector of complex
samples.

`kernels::wavelets::wavelet_packet` decomposes both low and high branches into
equal-width leaf bands, with the low branch preceding the high branch, and
`inverse_wavelet_packet` reconstructs a signal from that leaf matrix. `FrftPlan`
reuses the eigenbasis of the discrete fractional Fourier transform for multiple
orders on signals of the same length.

[Plan construction](../src/kernels/wavelets/fractional.rs) splits the periodic Harper operator into even and odd reflection blocks. Sturm bisection and two-sided elimination solve each tridiagonal mode independently. A Fourier sample checks its phase. At fixed binary64 precision, planning and applying a plan each take $O(n^2)$ work. The folded eigenvectors store about half the entries of a full basis. Materializing the full transform matrix still takes $O(n^3)$ work. Scaling very small inputs before projection delays subnormal rounding until synthesis.

One-dimensional real FFTs share their even-length packing and twiddles. Wide
strided axes can run in parallel through contiguous batches. The power-of-two
complex entry points in `kernels::transforms` preserve their historical scalar
radix-2 rounding order.

`fftconv::convolve_overlap_save` computes full linear convolution in independent
blocks. `OverlapSavePlan` reuses the filter spectrum and scales extreme amplitudes
before transforming; its native batch operator accepts flat measured recordings
and zero-based row offsets, retains empty rows, and gives the product of sample and
tap units. `autocorrelate` returns the nonnegative lags of the linear
autocorrelation, starting at the sum of squares.

`firwin_lowpass` and `firwin_bandpass` design Kaiser-windowed FIR filters with
cutoffs normalized to Nyquist. `frequency_response` instead takes cycles per
sample, with Nyquist at 0.5. `sos_filter` accepts second-order sections, and
`resample_poly` applies centered, rational-rate polyphase FIR resampling.

The stationary wavelet pair `swt` and `iswt` uses periodic boundaries with one
coefficient per sample in every band, including for odd input lengths. Both reuse
the approximation buffer between levels and preserve coefficient order across
worker counts. `wavelet_soft_threshold` and `wavelet_hard_threshold` denoise detail
bands using a threshold in the units of the input samples.

### Finite numerical transforms

The `num_transform_*_checked` exports report a value, an absolute error estimate,
`converged`, and the actual evaluation count. The Mellin, inverse Mellin, Hilbert,
Hankel and Stieltjes callbacks use dimensionless transformed coordinates and retain
the callback amplitude dimension. For scales with physical units, normalize the
coordinates and apply the analytic scale factor to the result. Adaptive error
estimates cover only the finite interval. Laplace contours and Gaver–Stehfest
compare two resolutions, so their error estimate is empirical. Expose analytic
callbacks on the entire chosen contour and choose shifts to the right of the
relevant singularities.

Mellin–Barnes uses a pole-free vertical segment. Meijer G additionally requires the
vertical line to separate the two numerator pole families. Both finite estimates
exclude the omitted contour tails. The Borel polynomial preserves the common
coefficient dimension and expects a dimensionless series argument.

### Time series and state estimation

`num_timeseries_integrate(differences, initial)` undoes the number of first
differences specified by the length of `initial`. The inputs share one dimension
and the reconstructed samples retain it.

`num_timeseries_rolling_moments(samples, window, ddof)` returns `mean` and
`variance` vectors for complete windows in start order. Means retain the sample
dimension and variances square it. Use `ddof=0` for population variance or
`ddof=1` for sample variance with a window of at least two. A positive width larger
than the series gives two empty vectors; samples must be finite and `ddof` must be
smaller than the width.

`num_timeseries_kalman_filter(y, f, h, q, r, x0, p0, observation_scale)` returns
filtered and predicted means, the rank-three filtered covariance history in time
order, and log likelihood. The first prediction uses the given prior. State
components share one dimension and observations another, with the observation
matrix mapping between them. The positive `observation_scale` uses observation
units and defines the reference for the dimensionless log likelihood. Covariance
matrices use squared units of the corresponding state or observations.

`num_timeseries_kalman_smooth(y, f, h, q, r, x0, p0)` returns one smoothed state
mean per observation in time order. The solve requires a positive-definite
predicted covariance at each backward step.

## Control and state-space models

`num_control_c2d_zoh(a, b, c, d, dt)` discretises a continuous model under a
zero-order hold and returns the portable record `{a, b, c, d, dt}`. Specify a
positive `dt` with time units. For `n` states, `m` inputs and `p` outputs, pass
matrices with shapes `[n,n]`, `[n,m]`, `[p,n]` and `[p,m]`. A continuous `a` has
inverse-time units, its discrete counterpart is dimensionless, and the discrete
`b` gains one factor of time.

`num_control_simulate_discrete(model, x0, inputs)` accepts the record directly.
`num_control_simulate_continuous(a, b, c, d, x0, inputs, times)` also accepts a
strictly increasing measured time grid, with one input row per time. Both return
one output row per input row, starting with the output at the given initial state,
including the direct feedthrough `d`. Continuous simulation holds each input until
the following sample.

`num_control_transfer_new` prepares a normalized continuous-time SISO model from
finite numerator and denominator coefficient vectors in descending powers of the
Laplace variable; use `_new_proper` when you need a state-space step response. The
native handle can be reused for frequency evaluation, zeros, stability, series,
parallel and negative feedback connections, and pole and zero queries reuse results
within that handle's session.

Choose a common reference time and express both coefficients and samples in that
scale before calling the ABI. Coefficients, frequency, time and response are
dimensionless normalized values at this boundary. An absent margin on the internal
log-frequency grid is `None`, while a pole or numerical failure produces a checked
error. Magnitude margin is in dB and phase margin in degrees. Release a handle with
`num_native_release` when finished.

`num_control_pid_response` uses a proper prepared transfer model and a normalized
time grid. `num_control_simulate_pid` accepts sampled error, a positive interval
and optional ordered output limits. Both use parallel gains `kp`, `ki`, `kd` and an
optional positive `filter_time`; scope the gains and samples to the same reference
time and error scales. Output saturation freezes the integrator when its next
contribution would push it farther past the bound.

`num_control_era` fits a discrete single-input model from normalized input samples
and a sample-by-output tensor; the first input sample must be nonzero. Call
`num_control_era_matrices` to inspect the fitted A, B and C matrices.
`num_control_impulse_response` starts at a zero first sample and returns one column
per output. The model has no direct feedthrough. Release it with
`num_native_release`.

`num_control_mpc_prepare` takes normalized discrete A and B matrices, a positive
sample time, and a record of horizons, diagonal weights and optional component
bounds. Input weights must be positive. The prepared handle stores the prediction
maps, Hessian and constraint rows, which are reused across
`num_control_mpc_closed_loop` calls; each sample shifts the constraints to the
current state, and an infeasible or non-finite solve returns an error. The native
route limits matrix size, horizons and rollout work. Each trajectory includes the
initial state. Release the plan with `num_native_release`.

## Statistics and survival

A uniform density takes its full value at both endpoints, including mixed exact and floating inputs. Discrete masses vanish off the integer lattice. `poisson_dist` and `chi2_dist` alias `poisson` and `chi_squared`. Both endpoint quantiles of a degenerate Bernoulli law equal its single support point. `NormalDist` shares its density, CDF and quantile kernels with `Distribution::Normal`.

`num_descriptive_quantiles`, `num_stats_percentile`, `num_iqr` and `num_robust_iqr` use Hyndman–Fan type 7. A percentile of `p` interpolates at zero-based index `(n - 1) * p / 100` in the sorted sample. For `[1, 2]`, the 25th and 75th percentiles are 1.25 and 1.75, so the IQR is 0.5. `num_robust_quantiles`
accepts all nine Hyndman–Fan definitions, and `num_robust_weighted_quantiles`
inverts the weighted empirical CDF. Each batch shares an ordered sample, returns
results in query order, and preserves the sample units. `num_robust_ecdf_batch`
requires matching sample and query units and returns probabilities.

`bootstrap_ci` returns percentile intervals, and `bootstrap_basic_ci` reflects the
percentile bounds around the statistic of the observed sample. Both use a seeded
resample stream and return lower and upper bounds for finite normalized data. The
median, MAD and IQR paths evaluate large batches across the active workers and
reuse resampling storage. Aevia exposes both operations in `Rssn_Numeric`.

`num_descriptive_histogram` derives uniform edges from the sample, while
`num_descriptive_histogram_edges` accepts strictly increasing finite edges in the
sample's units, allowing the same bins across datasets. Both count interior edges
in the bin above and include the highest edge in the final bin. The explicit-edge
operation requires every observation to fall within the supplied range. Large
samples with a modest number of bins use private counters that merge to the same
integer counts for any worker count.

`num_stats_ext_adjust_p_bh`, `num_stats_ext_adjust_p_by` and
`num_stats_ext_adjust_p_holm` adjust dimensionless p-values in their original
order. Benjamini–Hochberg controls the false discovery rate under independence or
positive regression dependence of null tests; Benjamini–Yekutieli allows arbitrary
dependence; Holm controls the family-wise error rate.

`num_native_online_covariance_push_batch` accepts a row-major observation matrix
with the dimensions of the accumulator. It commits only after the entire batch
succeeds, combining large shards in a fixed order regardless of worker count.
`num_native_online_covariance_correlation` returns a dimensionless Pearson
correlation matrix, or `None` if any column is constant or there are fewer than two
observations. `num_distributions_multivariate_normal_log_pdfs` factors the
covariance once for all query rows and requires data normalized to a common
dimensionless reference.

`num_survival_kaplan_meier(time, event, confidence)` returns event times, at-risk
and event counts, probabilities, Greenwood variance and log-log confidence bounds.
The time tensor may carry a physical dimension. `num_survival_median(curve)`
returns the first time at which the curve drops to one-half or below, or an empty
option when it never does.

`num_survival_fit_cox(time, event, covariates, ties, max_iterations, tolerance)`
fits the partial likelihood on dimensionless covariate rows without an intercept.
Censored observations remain in their time's risk set. Use `"breslow"` or
`"efron"` for ties. The fitted record contains the coefficients and convergence
diagnostics; pass it to `num_survival_predict_cox(fit, covariates)` for relative
hazards. Prediction requires the same column order and count as the design.

## Geometry, meshes and CAD

`num_meshgen_delaunay_2d_incremental(points)` accepts 3 to 4096 distinct planar
points and returns counter-clockwise triangles with zero-based vertex indices. The
coordinate tensor has one common dimension.
`num_meshgen_triangle_areas(points, triangles)` and
`num_meshgen_tetra_volumes(points, tetrahedra)` produce areas and volumes in cell
order, with squared and cubed coordinate units. Out-of-range vertex indices give
domain errors, and degenerate cells have zero measure.
`num_meshgen_min_angle_deg` reports the smallest angle in degrees.
`num_meshgen_boundary_faces` keeps faces incident to exactly one tetrahedron and
preserves their winding; positively oriented tetrahedra give outward faces.

`num_cad_mesh_new` accepts measured Cartesian vertices and zero-based exact
triangle indices in separate three-column tensors. Mesh queries share a cached
edge-incidence summary. Signed volume has dimension `Length³` and requires a closed
consistently wound surface. Welding and repair accept a length tolerance, return
new meshes and report what changed.

`num_cad_mesh_boolean` combines two connected, outward-wound convex shells with
`union`, `difference` or `intersection`, returning a new measured mesh. Empty
intersections return an empty mesh, and unsupported geometry or exhausted work
limits return an error. In Aevia, use `Rssn_Cad.mesh_boolean` with the same three
operation names.

The STL operations accept and return in-memory ASCII text or byte tensors. Pass the
positive length represented by one coordinate unit in the file. A read model may
repeat vertices across triangles, so weld the mesh before examining topology.
Release each handle with `num_native_release`.

`num_cad_step_read_text` reads bounded planar STEP solids with straight `LINE`
edges and returns a tensor of mesh handles. Declared STEP length units are
converted to metres; unitless coordinates are interpreted in metres.

## Graphs, grids and PDE

`kernels::graph::Graph` stores directed arcs, including self-loops and parallel
arcs. `Graph::from_edges` validates a batch and reserves each adjacency list before
insertion. Model an undirected weighted graph with two equally weighted arcs per
edge.

| Operation | Contract |
|---|---|
| Dijkstra | Single-source shortest paths with nonnegative weights |
| Bellman–Ford | Single-source shortest paths with negative weights, rejecting negative cycles reachable from the source |
| DAG shortest paths | Single-source shortest paths in linear time on directed acyclic graphs, including negative weights |
| Floyd–Warshall | All-pairs shortest paths in row-major order; a negative matrix diagonal signals a negative cycle |
| Topological sorting, strong and weak components | Edge weights are ignored. Strong component labels follow topological order; weak component labels follow the smallest vertex in each component. The symbolic SCC operator shares the iterative strong-component traversal. |
| Multi-source BFS and condensation | BFS reports the nearest-source hop count, with no distance for an unreachable vertex. Condensation returns topologically numbered strong components and deduplicated edges between them. |
| Articulation points and bridges | Takes one endpoint pair per undirected edge and preserves parallel edges. Returns cut vertices and bridge endpoints. |
| Prim's minimum spanning forest | Preserves all components and isolated vertices of an undirected input represented by symmetric arcs |
| PageRank | Counts each outgoing arc separately and redistributes dangling mass uniformly |
| Dinic maximum flow and minimum cut | Uses finite nonnegative capacities and distinct terminals. Returns the flow value and a Boolean mask for the source side of a minimum cut. |

The `num_native_graph_*` handles retain the physical dimension of edge weights.
Bulk construction takes a two-column endpoint matrix and a rank-one weight tensor.
Path records return `distances` in coherent edge units and `previous` as optional
predecessor indices; unreachable distances are positive infinity. Maximum flow
returns its `value` in coherent capacity units and a dimensionless `source_side`
mask. Native weighted graphs allow up to 256 vertices and 65,536 arcs, and the
maximum-flow call further limits `V² E` to 50 million. Consult the manifest for the
callable names and typed schemas.

`solve_transport_sampled_nd` keeps the initial state, snapshots at the requested
step interval, and the final state if it falls between intervals. Its typed adapter
`num_grid_dimensional_solve_transport_sampled_nd` counts retained snapshots
separately from the work required to advance through all steps.

Symbolic heat, wave, Laplace and Poisson equations use one operator per family. The
problem determines its spatial dimension, and compatibility aliases include `_1d`,
`_2d` and `_3d`. Finite-difference families such as `heat_fd`, `wave_fd`,
`poisson_fd` and `advect_fd` infer spatial rank from the input shape on the unit
box. Boundary-aware variants accept Dirichlet or Neumann faces. Pure-Neumann
Poisson checks source and outward-flux compatibility and returns a zero-mean
result. The method-of-lines helper targets one-dimensional grids; consult the
explicit method for its supported boundary conditions.

For a disk or ball of positive radius, `pde_poisson_integral(g, radius, dimension)`
extends angular boundary data throughout the interior. It returns constant data
unchanged and reduces a single integer-frequency disk sine or cosine to a closed
form. General data use definite integrals whose bound variables are distinct from
parameters in the datum.

`sim::dimensional` uses x-fastest flat fields with axes `[nx]`, `[nx, ny]` or
`[nx, ny, nz]`. The shared transport paths support advection, diffusion and their
combination; the Poisson paths provide relaxation and multigrid. Other solvers
include wave, Euler, geometric fields and scenario-specific simulation drivers.
Scenario dimensions, field layouts and method options are part of the live scenario
catalogue. Verification compares against analytical solutions, dimensional
reductions, symmetry, convergence order or conservation, using
`tests/sim/dimension_coverage.rs` and `tests/kernels/dimension_coverage.rs`.

The fixed-step and adaptive scalar finite-volume solvers share the same
reconstruction and flux evaluation for all four schemes. They reuse work buffers
across steps and keep callback evaluations in cell order. The adaptive solver
controls temporal error on a fixed grid. Classical Lax–Friedrichs may require a
looser tolerance because its numerical viscosity depends on the timestep. See
`tests/fvm_facade_reuse.rs` and `tests/pde_adaptive.rs`.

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
| Complex coordinates, Riemann surfaces, Wirtinger and harmonic conjugates | `src/kernels/complex_coords.rs`, `src/rules/complex/riemann.rs`, `src/rules/complex/analysis.rs`, `tests/complex_coords_branches_diff.rs` |
| Full-matrix complex special functions (`f64`, `MpComplex`, `ComplexBall`) | `src/kernels/special_complex.rs`, `src/kernels/special_complex_ext/`, `tests/complex_special_matrix.rs` |
| Special contours, path deformation, Laurent/Padé/Borel, holonomic ODE and steepest descent | `src/kernels/contour_deform.rs`, `src/kernels/analytic_continuation.rs`, `src/kernels/steepest_descent.rs`, `tests/complex_contours_asymptotics.rs` |
| Verified complex root isolation, argument principle, Rouché and 1D homotopy | `src/kernels/complex_roots.rs`, `src/rules/solve/complex_roots.rs`, `tests/complex_roots_conformal_univalent.rs` |
| Conformal mapping, Schwarz–Christoffel, Szegő/Bergman kernels and univalent theory | `src/kernels/conformal.rs`, `src/kernels/univalent.rs`, `src/rules/complex/conformal.rs`, `tests/complex_roots_conformal_univalent.rs` |
| Complex integral transforms, Riemann–Hilbert and complex Risch–Bronstein | `src/kernels/complex_transforms.rs`, `src/kernels/riemann_hilbert.rs`, `src/rules/complex/transforms.rs`, `tests/complex_transforms_rh_risch.rs` |
| Complex dynamical systems, Böttcher/Koenigs, external rays and Newton basins | `src/kernels/complex_dynamics.rs`, `src/rules/complex/dynamics.rs`, `tests/complex_dynamics.rs` |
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
| Real tensor FFTs, cosine and sine transforms, Hilbert, zoom FFT, coherence, wavelet packets, stationary wavelets, overlap-save convolution and digital filtering | `tests/signal_transforms.rs` |
| Weighted paths, minimum cuts, graph isomorphism and native graph schemas | `tests/kernels/graph.rs`, `tests/native_discrete.rs` |
| Low-rank approximation and units of interpolation coefficients | `src/kernels/lowrank.rs`, `tests/native_linear.rs` |
| Optimisation, control, time series, survival, MCMC, meshes, CAD and arbitrary precision | unit tests in `src/kernels/{convex,milp,glm,timeseries,survival,mcmc,control,meshgen,cad,mp}/` |

The symbolic battery distinguishes exact-value checks from documented requests
that remain unresolved in symbolic mode. Use the named test as the source of its
expected behavior. Numerical answers also depend on precision, conditioning and
the applicable error thresholds.

### Adaptive quadrature with session callbacks

The three scaled entry points below accept a parameter vector, an integer
vector `[max_evaluations]`, positive reference scales D and E, a callback
budget and the integrand. Tolerances apply in normalized coordinates. The
value and absolute error indicator carry D × E. Numerical exhaustion returns
a convergence flag of false when an initial estimate exists. Exhausting the
host callback budget raises `BudgetExceeded`.

- `num_analysis_quadrature_integrate_hp_scaled` takes
  `[a,b,abs_tol,rel_tol]` and a scalar function of x.
- `num_analysis_quadrature_integrate_hp_breakpoints_scaled` appends sorted
  interior breakpoints. Its second callback argument is an integer giving
  the side of approach (−1 from the left, +1 from the right, 0 inside).
- `num_analysis_quadrature_cubature_smolyak_scaled` takes
  `[abs_tol,rel_tol,...lower,...upper]` and passes a vector to the callback.
  D is the product of the coordinate scales, E the integrand scale.

Rust callers can evaluate independent nodes concurrently using the corresponding
`_par` functions with a `Sync` integrand. Session callbacks run serially.

### Scalar roots and distribution endpoints

`solve_root_newton` accepts an exact zero or requires the last Newton step and the new residual to lie within the requested tolerance. The automatic `solve_root` search also checks the residual after a bracketed fallback. A sign change alone can straddle a pole. The explicit `solve_root_bisection` routine retains its interval contract and may return the remaining midpoint when its budget runs out.

For a continuous density, `pdf` uses the one-sided limit from the support at a finite endpoint. For example, `pdf(gamma_dist(a,3),0)` gives `oo`, `3` and `0` for `a = 1/2`, `1` and `3/2` respectively. The same rule applies at either end of a beta distribution.
