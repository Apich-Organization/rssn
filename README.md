# RSSN · Scientific computing in Rust

[English](README.md) | [简体中文](README.zh-CN.md)

[![Crates.io](https://img.shields.io/crates/v/rssn.svg)](https://crates.io/crates/rssn)
[![Docs.rs](https://docs.rs/rssn/badge.svg)](https://docs.rs/rssn)
[![Discord Server](https://img.shields.io/discord/1459399539403522074.svg?label=Discord&logo=discord&color=blue)](https://discord.gg/D5e2czMTT9)
[![Zulip Chat](https://img.shields.io/badge/chat-on%20Zulip-5e7ce2?logo=zulip&logoColor=white)](https://apich.zulipchat.com/)
[![License](https://img.shields.io/crates/l/rssn)](https://opensource.org/license/apache-2.0)
[![Scc Count Badge Code](https://sloc.xyz/github/Apich-Organization/rssn/?category=code)](https://github.com/Apich-Organization/rssn/)
[![DOI](https://zenodo.org/badge/DOI/10.6084/m9.figshare.31044715.svg)](https://doi.org/10.6084/m9.figshare.31044715)
[![OpenSSF Best Practices](https://www.bestpractices.dev/projects/17314/badge)](https://www.bestpractices.dev/projects/17314)
[![OpenSSF Scorecard](https://api.scorecard.dev/projects/github.com/Apich-Organization/rssn/badge)](https://securityscorecards.dev/viewer/?uri=github.com/Apich-Organization/rssn)
[![CodeScene Average Code Health](https://codescene.io/projects/88793/status-badges/average-code-health)](https://codescene.io/projects/88793)
[![CodeFactor](https://www.codefactor.io/repository/github/apich-organization/rssn/badge)](https://www.codefactor.io/repository/github/apich-organization/rssn)

RSSN combines a symbolic expression engine, numerical kernels and physics simulations. A Rust session can differentiate a formula, evaluate it at a point and compile it for repeated use. Python, Julia, C++ and R clients call the same native library. [Binding guides](bindings/README.md)

The [numerical callback guide](docs/NUMERICS.md#adaptive-quadrature-with-session-callbacks) covers one-sided integration and sparse grid cubature. The [binding contract](bindings/api/CONTRACT.md) explains how to refresh the language interfaces.

## One derivative, two results

RSSN 0.3.0 requires Rust 1.100 or newer. In an existing Cargo project, add the library with `cargo add rssn@0.3.0`. To try a local release checkout first, use `cargo add --path ../rssn`. Put the following in `src/main.rs` and run `cargo run`.

```rust
use rssn::api::*;

fn main() -> Result<(), ComputeError> {
    let s = Session::new();
    let x = s.sym("x");
    let request = diff(sin(x) * cos(x), x);

    let formula = s.compute(request, &Config::new())?;
    assert_eq!(formula.term.to_string(), "cos(2*x)");

    let at_zero = Config::new().numeric(1e-12).bind("x", 0.0);
    assert_eq!(s.compute(request, &at_zero)?.value, Some(1.0));
    Ok(())
}
```

## Symbolic integration with checked decisions

`Session::compute` can integrate `x*exp(atan(x))/(1+x^2)^(3/2)` as a mixed differential-field problem. Rust callers can ask `Session::analyze_integral` for a checked primitive, an exact residual, or a scoped obstruction with a replayable certificate. The same session supplies lexical premises for conditional rewrites and measure-interchange checks. [Examples and supported fragments](docs/SYMBOLIC_REASONING.md)

Symbolic integration also handles selected products of Airy, Bessel and polylogarithmic functions. Rust numerical kernels expose adaptive hp quadrature, sparse Smolyak grids, extrapolation of orders 4–20 and Parareal time parallelism. [Numerical interfaces and error assumptions](docs/NUMERICS.md)

[Multivariate factorization](docs/MULTIFACTOR.md) uses affine sections to avoid large mixed-radix degree boxes. The Rust kernels also support [continuous homotopy certificates and loop groups](docs/HOMOTOPY_TUBES.md) and [TT-cross sampling of implicit tensors](docs/TT_CROSS.md).

## Automated proving and certified operator interchange

RSSN fuses its Conditional E-graph (`CERG`) with the Trusted Proof Kernel (`TPK`) inside `Session::compute`. Polynomial sum-of-squares (`PolySign`) facts unlock conditional rewrites automatically, `CertifiedKernelBridge` verifies Schwarz mixed-partial symmetry, dominated/monotone convergence, and improper Leibniz interchange certificates, and branch refinement merges equal conditional arms on the e-graph.

```rust
use std::sync::Arc;
use rssn::api::*;
use rssn::deduction::{Context, Predicate};

let ctx = Context::default()
    .with_real("x")
    .with_real("y")
    .assuming_predicate(Predicate::Custom {
        name: Arc::from("C2Binary"),
        args: vec![Arc::from("K")],
    });
let s = Session::new();
let cfg = Config::new().with_deduction(ctx);

// Schwarz symmetry cancels mixed partial derivatives automatically in compute().
let expr = s.parse("diff(diff(K(x, y), y), x) - diff(diff(K(x, y), x), y)").unwrap();
assert_eq!(s.compute(expr, &cfg).unwrap().term.to_string().trim(), "0");
```

[Runnable Rust example](examples/automated_proving_and_interchange.rs) · [Architecture](ARCHITECTURE.md) · [Symbolic reasoning guide](docs/SYMBOLIC_REASONING.md)

## Exact integration and obstructions on high-genus curves

Pass an expression and a curve to `Session::reduce_abelian`. It works in the differential field defined by $D(z)=1$, $D(t)=y$, $y^2=q(t)$ and $D(y)=q'(t)/2$, with a square-free polynomial $q(t)\in\mathbb{Q}[t]$ of degree at least three. The result gives $F=D(G)+R$ in exact rational arithmetic. A zero $R$ certifies a rational primitive. A sufficiently high-degree polynomial part of $R$ certifies that an elementary antiderivative cannot exist.

The tests recover primitives for curves of genus 5 and 20 with ordinary and ramified poles. Adding $(z-1)t^{38}$ to the genus-20 integrand returns that exact remainder and certifies non-elementarity. CI differentiates the returned primitives and checks the identities independently with SymPy. [Rust tests](tests/abelian_reduction.rs) · [SymPy verifier](tests/abelian_oracle.py) · [Theorem 25 and Corollary 26](https://arxiv.org/html/2602.06873v1)

## Integrating a two-dimensional oscillatory phase

RSSN's Rust API `kernels::oscillatory::levin_2d` integrates complex amplitudes on rectangles. It splits Chebyshev collocation into small systems along one axis, integrates the two boundary contributions adaptively, and subdivides the rectangle when needed. The phase callback supplies the angle in radians and its two partial derivatives.

| Test | Measured result |
|---|---|
| Interior saddle, $e^{4096 ixy}$ on $[-1,1]^2$ | Absolute error $6.34\times10^{-15}$ against $4\mathrm{Si}(4096)/4096$. |
| Smooth coupled phase, frequency 2048 | **0.35 ms** with Levin and **20.2 ms** with tensor Gauss–Legendre. Both had absolute error below $2\times10^{-15}$. |

The benchmark used 12 Chebyshev points per axis and precomputed Gauss nodes and weights. Times are nine-run single-thread medians on a Core Ultra 7 258V with Rust 1.100 and `opt-level=1`. Gauss–Legendre was faster on the saddle case and on the coupled-phase case at frequency 128. [Regression and benchmark](tests/levin_2d.rs) · [Chen et al., §5](https://arxiv.org/abs/2506.02424)

## Integrating a rapidly oscillating phase

Over $1 \le x \le 2$, the phase of $e^{i\,100000x^2}$ completes about 47,746 cycles. A Levin collocation plan uses the phase and its derivative to prepare weights once. For each new amplitude $f(x)$, it evaluates just 12 samples in this example. The two panels show the accumulated phase in cycles and the amplitudes sampled at the same nodes.

![Accumulated phase and amplitude samples at 12 nodes](docs/figures/levin-nodes.png)

Both integrals have an independent check. Substituting $u=x^2$ gives the elementary antiderivatives of $e^{iwu}$ and $u e^{iwu}$ on $[1,4]$.

```rust
use rssn::kernels::oscillatory::LevinPlan;

let w = 100_000.0_f64;
let plan = LevinPlan::new(&|x| x * x, &|x| 2.0 * x, 1.0, 2.0, w, 12).unwrap();
let first = plan.integrate(&|x| 2.0 * x).unwrap();
let cubic = plan.integrate(&|x| 2.0 * x.powi(3)).unwrap();

let (s1, c1) = w.sin_cos();
let (s4, c4) = (4.0 * w).sin_cos();
let first_re = (s4 - s1) / w;
let first_im = (c1 - c4) / w;
let cubic_re = (4.0 * s4 - s1) / w + (c4 - c1) / w.powi(2);
let cubic_im = (c1 - 4.0 * c4) / w + (s4 - s1) / w.powi(2);
assert!((first.re - first_re).hypot(first.im - first_im) < 1e-17);
assert!((cubic.re - cubic_re).hypot(cubic.im - cubic_im) < 1e-17);
```

The fixed-node method targets smooth amplitudes and highly oscillatory phases without stationary points. For each of these two amplitudes, the test requires the complex result to agree with its analytical value within an absolute error of $10^{-17}$. [Levin quadrature tests](tests/levin_plan.rs)

Preparing the plan called the phase twice and its derivative 12 times. Each subsequent integral called the amplitude 12 times. In a binary64 run, the complex absolute errors against the formulas above were zero at the reported precision for $2x$ and $1.37 \times 10^{-20}$ for $2x^3$.

## Evaluate on both sides of a matrix jump

The matrix Riemann–Hilbert evaluator integrates the polynomial represented by the Gauss–Legendre collocation record against the Cauchy kernel. Its cardinal weights use one sequence of Legendre moments for the whole matrix. A separate evaluation of the removable limit avoids division by a nearly zero node distance. Callback count and the portable record format stay the same.

With 16 nodes for the triangular jump $G_{01}(t)=1-t^2$, the largest error across 48 probes at `z = iy`, with $|y|$ logarithmically spaced from $10^{-8}$ to $3$ fell from $3.61\times10^{-4}$ to $3.90\times10^{-16}$ against the closed-form integral. The regression also probes collocation nodes, endpoints and the far field. [Matrix regression](tests/riemann_hilbert_matrix_abi.rs) · [Spectral Cauchy methods](https://epubs.siam.org/doi/10.1137/1.9781611974201.ch6)

## Building a not-a-knot cubic spline

A not-a-knot spline on $n$ knots now uses a pivoted banded solve with linear time and storage. The timings below use the Rust `CubicSpline` API on $x=t+t^2$, with $t$ equally spaced on $[0,1]$, and $y=1+x(0.5+x(2-x))$. The largest absolute error across interval midpoints was $8.89 \times 10^{-16}$ or less at every grid size. [Cubic reproduction test](tests/interp_shape_preserving.rs)

| Knots | 4,097 | 8,193 | 16,385 | 32,769 | 65,537 |
|---|---:|---:|---:|---:|---:|
| Median construction time (ms) | 0.510 | 1.075 | 2.050 | 3.929 | 8.092 |

Each median covers nine constructions with the input arrays prepared in advance. The measurement used an Intel Core Ultra 7 258V on Windows 11, Rust 1.100.0 and `opt-level=1`.

## Deriving a recurrence from a sum

Give RSSN only the summand $\binom{n}{k}^3$. The Zeilberger operator returns an order-two recurrence and its rational telescoping certificate. Starting from $F_0=1$ and $F_1=2$, the example computes $F_{20}=20\,836\,827\,035\,351\,596$ and checks every value from $F_2$ through $F_{20}$ by independent exact summation. [Runnable Rust example](examples/creative_telescoping.rs) · [Zeilberger’s paper](https://sites.math.rutgers.edu/~zeilberg/mamarim/mamarimhtml/fast.html)

## Follow a charged particle through a strong field

The analytic Lorentz step advances both momentum and position to a requested observer time. It covers constant electromagnetic fields, including crossed fields whose two invariants vanish. A midpoint field sampler extends the same step to second-order tracking in smooth prescribed fields. [Runnable example](examples/relativistic_particle.rs) · [Analytic pusher background](https://arxiv.org/abs/1910.04591)

On the example's null-field trajectory at 93⅓ seconds, a single step matched the closed-form result to floating-point precision. In a powers-of-two sweep, independent observer-time RK4 first met the same $10^{-8}$ endpoint tolerance at 8,192 steps. The two median times were **0.44 µs** and **512 µs** on a Core Ultra 7 258V, using Rust 1.100 at `opt-level=2` with one thread. [Accuracy and benchmark](tests/relativistic_particle.rs)

## Simulate fields and particles

Explicit heat, transport, wave and FDTD solvers can keep evolving fields on a selected GPU. CPUs use vectorized stencil and particle kernels where available. On an i5-7300U, the four-worker AVX2 heat solver advanced a `513 × 511` grid 32 steps in **6.90 ms**, down from **35.87 ms**, with identical results. In a separate single-thread benchmark with 1,024 particles, the 3D direct N-body field went from **6.66 ms** to **1.90 ms** with the same per-target summation order. [Solver coverage and fallback rules](docs/BACKENDS.md#simulation-acceleration)

## Other paths through RSSN

| Task | Entry point |
|---|---|
| Simplify, integrate or solve with assumptions | [Symbolic calculus](examples/symbolic_calculus.rs) and the [e-graph architecture](ARCHITECTURE.md) |
| Check physical dimensions and convert units exactly | [Units and dimensions](examples/units_and_dimensions.rs) |
| Fit and integrate a cubic spline | `kernels::approx::CubicSpline` supports natural, clamped and not-a-knot ends with linear construction time and storage. [Reference tests](tests/interp_shape_preserving.rs) |
| Compile once and evaluate repeatedly | [Compiled expressions](examples/compile_expression.rs) and [execution backends](docs/BACKENDS.md) |
| Simulate a field and export the result | [Simulation post-processing](examples/sim_postprocess_vis.rs) includes HDF5, VTK and image output. |
| Embed a host function in a numerical solver | [Python, Julia, C++ and R examples](bindings/examples/README.md) |

The default build includes the Cranelift JIT, NumPy file support and the wgpu device backend. Use `--no-default-features` for a minimal Rust build. From a checkout, run `bazel run //:example -- quickstart` for the API tour or `bazel test //:bindings_test` for the four language suites. [Build guide](docs/BUILDING.md) · [Examples](examples/README.md) · [Numerical coverage and limitations](docs/NUMERICS.md)

[Documentation](docs/README.md) · [Preprint and reproduction guide](preprint/README.md) · [API reference](https://docs.rs/rssn) · [Changelog](CHANGELOG.md) · [Contributing](CONTRIBUTING.md) · [Security](SECURITY.md) · [Code of conduct](CODE_OF_CONDUCT.md) · [Apache 2.0 license](LICENSE) · [Attributions](ATTRIBUTIONS.md)
