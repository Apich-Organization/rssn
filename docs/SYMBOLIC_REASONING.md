# Scoped reasoning and certified integration

[简体中文](SYMBOLIC_REASONING.zh.md) · [Architecture](../ARCHITECTURE.md)

## Integrate a mixed tower

```python
import rssn

s = rssn.Session()
request = s.parse("integral(x*exp(atan(x))/(1+x^2)^(3/2), x)")
print(s.compute(request).text)
```

The result is equivalent to $(x-1)e^{\arctan x}/(2\sqrt{1+x^2})$ for real $x$. The ordinary symbolic entry point uses fast paths and may discard candidates through compatibility heuristics. For a checked decision, use the Rust `Session::analyze_integral` or `Session::analyze_elementary_integral` entry with the integrand and variable as separate terms. The latter restricts the result to elementary functions.

| Decision | Meaning |
|---|---|
| `Solved` | The solver verified the primitive's derivative within the reported fragment. |
| `Partial` | The solver verified the primitive part and retained the exact residual. |
| `ProvenObstruction` | The certificate rules out the elementary primitive in the reported scope. Call `Session::check_integration_obstruction` with the original integrand, variable and configuration to replay it. |
| `Unknown` | The algorithms or configured work limits left the problem open. |

Admitted layers share arithmetic, differentiation, branch checks, and exact change of basis. The implementation covers primitive, exponential, tangent and algebraic layers, verified finite algebraic constant embeddings, and several classes of Trager divisor and residue reductions. Registered special-function rules can construct a checked primitive for a supported residual. General singular relative curves, relative models with multiple unconstrained special places, and differential equations without verified complete bounds can remain open. [Mathematical models and certificate boundaries](RECURSIVE_INTEGRATION.zh.md)

## Provide and inspect proof context

Use `deduction::Context` and `Config::with_deduction` to supply exact-real, scalar-domain and analytic premises to a `Session`. Legacy `Config::assume` declarations also contribute to the context. `Session::compute_with_support` returns the equality support for a traced transformation. It records the premises and real-domain requirements used by the selected equality, so a host can preserve them when a term leaves its scope.

The standalone `deduction::higher_order` API separates `prove` from `check`. A `Goal` is checked against a `Theory` and explicit `Limits`. Its terms support typed lambda abstraction, application, universal and existential quantification, exact-real atoms and logical connectives. The e-graph proposes equalities and instances for replay, including under capture-checked binders. Scoped rewrite schemas use `Installer::scoped_theorem`. Unproved or exhausted search leaves the goal open. [Public proof examples](../tests/higher_order.rs) · [Scoped rewrite tests](../tests/scoped_theorems.rs)

## Check interchange and convergence

Use `Session::explain_measure_integral` and `Session::explain_disintegrated_integral` to inspect certificates. The corresponding `check_*` methods replay them against the exact request and current premises. `Session::explain_convergence` distinguishes ordinary, conditional and absolute convergence from the supported divergence conclusions. The selected theorem tells the host which prerequisite was used.

Tonelli checks measurable nonnegative integrands under the applicable sigma-finiteness premises. Signed Fubini checks absolute integrability. The supported models include dependent bounds, weighted and restricted products, counting and atomic factors, selected nonlinear joint singularities, and finite labeled joint laws with explicit posterior kernels. Other named measures require checked models or explicit premises, and analysis can remain open when there is no supported chart or comparison certificate. [Finite joint laws](FINITE_JOINT_MEASURES.md) · [Measure tests](../tests/general_measure.rs)

## Default-compute integration, PolySign, and diagnostics

- **Automatic SOS & Co-Graph Propagation**: During normal `Session::compute`, `Graph::derive_facts` infers polynomial signs via `O(n)` diagonal SOS, `propagate_props` syncs `deduction::Context` decisions into the `Prop` co-graph, and `Conditional` collapses `exact_ite`/`guarded` via `deduction::try_case_merge`.
- **Default Interchange Kernels**: `DifferentiateIntegral` (fixed-interval & `ImproperLeibnizCertificate`), `SchwarzSymmetry` (mixed partial symmetry), and `LimitIntegralInterchange` (`MonotoneConvergenceCertificate` / `DominatedConvergenceCertificate`) fire automatically in `Tier::Reduce` when the required `deduction::Context` premises are present, recording `Judgment`s in the Trusted Proof Kernel (`deduction::kernel`).
- **Nonlinear Polynomial Sign (`PolySign`)**: Call `deduction::prove_sparse_poly_sign` (or `prove_poly_sign`) for SOS/CAD sign certificates with exact rational counterexamples on refutation.
- **Unified Diagnostics & Verification**: Use `Session::verify_judgment` to verify any `Judgment` against a `Context`, and `Session::diagnose_integral` to inspect structured `ProofDiagnostic`s (attempted strategies, minimal missing premises, counterexamples, or budget exhaustion). [Extreme proving tests](../tests/extreme_proving.rs) · [Extreme integration tests](../tests/extreme_integration.rs)
