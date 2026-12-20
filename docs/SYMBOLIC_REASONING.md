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

Admitted layers share arithmetic, differentiation, branch checks, and exact change of basis. The implementation covers primitive, exponential, tangent and algebraic layers, verified finite algebraic constant embeddings, and several classes of Trager divisor and residue reductions. Registered special-function rules can construct a checked primitive for a supported residual. General singular relative curves, relative models with multiple unconstrained special places, and differential equations without verified complete bounds can remain open. [Mathematical models and certificate boundaries](RECURSIVE_INTEGRATION.md)

### Tangent extensions over logarithms and exponentials

For $t=\tan(\log x)$, a primitive of $(2\log x-2t\log^2 x)/(x(1+t^2))$ is $\log^2 x/(1+t^2)$ wherever the expressions are defined. The special factor $1+t^2$ couples two coefficient equations. The [tower solver](../src/rules/calculus/risch/tower_rde/phase.rs) treats them as one equation $(D+a)z=b$ over $K(i)$. It reduces repeated normal poles together, then solves for the outermost Laurent coefficients. Across lower tower levels the logarithmic derivative of $z_k\overline{z_k}$ can reveal a resonant index beyond the support of the right-hand side. Every candidate must satisfy the exact differential equation. Failure of this construction leaves the question open.

### Rational reconstruction in mixed towers

For $Dy+ay=b$ in $K(t)$, set $P=qy$ with $q=\mathrm{den}(b)$. Clear denominators to get $A DP+B P=C$. The [lifting solver](../src/rules/calculus/risch/tower_rde/lift.rs) selects $V\mid A$ coprime to $B$. For $P$ regular at $V$, its residue is $U=C/B\bmod V$. Writing $P=U+VZ$ gives

$$A DZ+(B+(A/V)DV)Z=(C-A DU-BU)/V.$$

Repeated gcds remove resonant factors while retaining the residues already determined. Rational reconstruction can recover extra denominator factors, including $t$ in exponential extensions. The reconstruction budget counts coefficients inside nested rational functions, including intermediate Euclidean remainders. Success requires exact substitution into the original equation. Failure leaves existence open.

### Real primitives on conics

For $y^2=D(x)$ with square-free quadratic $D$, [Hermite reduction and local coordinates](../src/rules/calculus/algebraic_quadratic/conic.rs) split the residual differential into $R(x)\,dx+S(x)\,dx/y$. Both partial fractions are checked by recombination. Linear and quadratic factors admit reciprocal coordinates at real poles and paired real formulas for conjugate poles. No rational base point on the conic is required. For example, on the principal sheet of $y^2=x^2+1$, the solver can use $\operatorname{asinh}(x)$ for a primitive of $1/y$. This avoids cancellation in $\log(x+y)$ for large negative $x$.

Rationalization can expose a pole on the opposite sheet. For example, $(y-1)/x^2=1/(y+1)$ extends through zero for $y=\sqrt{1+x^2}$. The solver compares denominator multiplicities with those of the norm of the numerator and declines this path if a regular sheet could be lost. Higher residual factors also return control to the other integration methods.

### Logarithmic differentials on algebraic curves

For $f\,dx=c\,d\log v$ with rational $c$, a place of ramification index $e$ over a finite prime $p$ contributes the value $c\,\mathrm{ord}(v)/e$ to the spectrum of $(p/p')f$. At infinity use $-xf$. Opposite residues can cancel in the first trace, but their squares add in the second. The solver locates finite candidates through double poles of $\mathrm{Tr}(f^2)$ and uses Newton identities on the specialized power traces. A proposed weight still requires an invertible element and an exact logarithmic derivative check. An unsplit spectrum or exhausted search leaves this method inconclusive.

For sparse rational solves, the directed dependencies of the pivot minor define strongly connected blocks. Independent blocks at the same reverse height can run together. The solver verifies the assembled answer over $\mathbb Q$. In particular, a row that vanishes modulo a chosen prime may still impose a rational constraint. The exact nullspace fallback back-substitutes for a single free coordinate.

### Relative residue obstructions and irregular systems

Over an admitted differential tower, let $p$ be a square-free normal block and $h=p f/Dp$ in a separable extension of rank $n$. The [projected residue check](../src/rules/calculus/risch/recursive_field/relative_residue/projected.rs) first verifies that every power trace $\mathrm{Tr}(h^j)$, $1\le j\le n$, is regular at $p$. Newton identities then certify integrality even if the chosen power basis degenerates. The induced derivation on the residue algebra uses $\delta t=-D_K(p)/\partial_t p$. A nonconstant specialized trace supplies an obstruction under the tower's Liouville hypotheses. Replay checks all orders again. A pole in a higher trace invalidates this argument even when the first trace is nonconstant.

For $E y=B y+f$ with $E=t\,d/dt$, the [weighted indicial pencil](../src/rules/calculus/risch/linear_rde/local/shear.rs) uses a maximum-weight assignment on signed pole orders $h_{ij}$, including the derivative diagonal. Its dual gives integer shifts satisfying $h_{ij}+s_j\le r_i+s_i$. With $z_i=t^{s_i}y_i$, multiplication by $t^{r_i}$ regularizes each row. Beyond the scaled forcing order, the leading vector at pole order $m$ must lie in the kernel of the indicial matrix. Its positive integral determinant roots bound $m$, giving $m+s_i$ for the original coordinate. An identically singular pencil leaves the scalar annihilator route available.

### Resonance in an exponential extension

For $Dt=rt$ and $Dy+ay=b$, the [exponential solver](../src/rules/calculus/risch/tower_rde/exponential.rs) constrains possible resonances at zero and infinity. A resonant mode requires a logarithmic derivative in the lower field. For a common denominator $H$, its cleared numerator must vanish modulo $\gcd(H,DH)$. Bounds at infinity supply additional linear conditions. The solver eliminates unknown lower exponential degrees before choosing the Laurent bounds.

After writing $y=P/q$, the solver clears denominators to get $hDP+gP=F$ and determines coefficients from both ends. If the remaining part is $t^k U$ with $\deg U<\deg h$, divide the residual by $t^k$ and multiply by $g^{-1}$ modulo $h$. Both derivative terms vanish in this quotient, so the residue determines the entire block. The original equation still has to hold exactly. Inconclusive bounds or a wider block leave other methods available.

## Integrate cyclotomic factors

For `integral(1/(1+x^10),x)`, rational partial fractions expose cyclotomic factors $F$, identified by comparing coefficients exactly. Hermite reduction first removes repeated powers. Evaluating $N(F')^{-1} \bmod F$ at each primitive root gives the simple residues. Pairing conjugates yields real logarithms and arctangents. For $1/(1+x^n)$ the residue at each root $z$ simplifies to $-z/n$. This recognition step applies specifically to cyclotomic factors, subject to the factorization and order search budgets. [Integral and pole regressions](../tests/calculus_algebra_release.rs)

## Compute with sparse matrices

`sparse(m,n,list(list(i,j,v),...))` uses one-based row and column indices. Both `nnz(S)` and `sp_nnz(S)` count nonzeros after summing duplicate positions. Addition, scaling, transposition and multiplication preserve sparse storage. Products compress the active shared indices and output columns before restoring logical coordinates. To build floating-point preconditioners, pass zero-based indices to `num_csr_model_from_triplets` and supply the resulting five-field record to `num_sparse_{lu,ilu,ic,auto}_model_build`.

## Inspect a Gröbner basis computation

The Rust functions [`f4_basis_with_stats_in`](../src/rules/poly/f4.rs) and [`f5_basis_with_stats_in`](../src/rules/poly/f5.rs) take a coefficient domain, generators, monomial order and algorithm-specific limits. Each returns `(Option<Vec<GPoly>>, stats)`. A stopped run retains its counters and returns `None` for the basis. An empty basis is a successful result for the zero ideal.

F4 counts dequeued pairs, chain discards, completed matrices, row subtractions and new polynomials. Peak row and column counts include matrices submitted to elimination even if the reduction budget runs out. F5 counts signature reductions and criterion discards. Its two flags distinguish a resource limit in the signature loop (`matrix_fallback`) from an unavailable FGLM order conversion (`matrix_order_fallback`). Both can lead to F4. The F5 counters exclude that matrix work.

These diagnostics describe one domain. For a rational input, they bypass multi-prime reconstruction. F4 measures the requested order directly. For the operator routes, see `f4_via_in` and `f5_basis_in`.

## Integrate products of special functions

Both `integral` and `Session::analyze_integral` can construct rational combinations of a finite family of functions closed under differentiation. The checked entry reports `SpecialFunctionIdentity`. For example, differentiating $x A(x)^2 - A'(x)^2$ gives $A(x)^2$ because $A''(x)=xA(x)$ for $A=\operatorname{Ai}$.

| RSSN expression | Structure used |
|---|---|
| `integral(airyai(x)^2,x)` | Three monomials in Ai and its derivative |
| `integral(x*besselj(2,x)^2,x)` | Adjacent orders of the same Bessel family |
| `integral(airyaiprime(x)*si(x)+airyai(x)*sin(x)/x,x)` | Product of an Airy pair and a chain ending in sine and cosine |
| `integral(polylog(2,x/2)/x,x)` | Extend the chain once to obtain $\operatorname{Li}_3(x/2)$ |

The input may contain products with rational weights and rational arguments in $x$. Supported generators include Ai, Bi and their first derivatives, Bessel J, Y, I and K of rational order, `ei`, `si`, `ci`, `shi`, `chi`, `erf`, `erfc`, `erfi`, upper `gamma_inc` of rational shape and `polylog` of positive integer order. Exponential, trigonometric, hyperbolic, logarithmic and rational-power factors can accompany them. Bessel orders separated by integers share a recurrence. For a degree-$d$ product in a single pair the basis has at most $d+1$ monomials.

For rational parameters and a rational argument $z(x)$, simultaneous integer shifts of the numerator and denominator parameters of a generalized hypergeometric function can share a basis of rank $q+1$. The solver expands the Euler operator in falling factorials to obtain derivatives without division by $z'(x)$. Terminating series reduce to polynomials. For nonterminating series the solver requires $p \le q+1$. One extra primitive is available from $z\,{}_{p+1}F_{q+1}(a,1;b,2;z)$, since the extra parameters divide coefficient $k$ by $k+1$.

For the basis column $B$ with $B'=M B$, the target $b^T B$ has a primitive $c^T B$ if $c'+M^T c=b$. The solver forms a directed edge for each nonzero Leibniz coefficient. Weakly connected components give separate rational systems. A component wider than 12 coordinates can still fit when each strongly connected component has at most 12 coordinates and the joint finite section fits the existing 262,144-cell budget. Along the resulting acyclic graph the solver propagates pole and growth bounds, preserving all integration constants for the joint solve. For a coupled block $y'=A y+f$, the identity $D^k y_i=v_k y+w_k$ evolves by
$$
v_{k+1}=v_k'+v_k A,\qquad w_{k+1}=w_k'+v_k f,\qquad (v_0,w_0)=(e_i^T,0).
$$
A linear dependence of the $v_k$ yields a scalar differential equation. Bounding the same combination of the $w_k$ accounts for poles inherited from earlier blocks. Each candidate is differentiated again over $\mathbb Q(x)$ before rendering. Independent components and the separate hyperexponential and conjugate Fourier modes use the execution policy and commit in deterministic order. Workers do not mutate the expression graph.

The differential equations apply only to registered built-ins and their built-in companions. A host function with the same name does not inherit an equation. The identity holds locally on common regular branches. Direct endpoint subtraction checks both expressions, using exact Sturm counts on rational intervals to exclude poles and enforce real branch conditions. Unsupported arguments, exhausted budgets and failures in this basis leave other methods available. Such a failure cannot justify an elementary obstruction. [Product tests](../src/rules/calculus/risch/holonomic/tests.rs) · [Block pole bounds](../src/rules/calculus/risch/linear_rde/triangular.rs)

## Provide and inspect proof context

Use `deduction::Context` and `Config::with_deduction` to supply exact-real, scalar-domain and analytic premises to a `Session`. Legacy `Config::assume` declarations also contribute to the context. `Session::compute_with_support` returns the equality support for a traced transformation. It records the premises and real-domain requirements used by the selected equality, so a host can preserve them when a term leaves its scope.

The standalone `deduction::higher_order` API separates `prove` from `check`. A `Goal` is checked against a `Theory` and explicit `Limits`. Its terms support typed lambda abstraction, application, universal and existential quantification, exact-real atoms and logical connectives. The e-graph proposes equalities and instances for replay, including under capture-checked binders. Scoped rewrite schemas use `Installer::scoped_theorem`. Unproved or exhausted search leaves the goal open. [Public proof examples](../tests/higher_order.rs) · [Scoped rewrite tests](../tests/scoped_theorems.rs)

### Commutative equality under scoped premises

For a commutative parent, [trace replay](../src/graph/proof_trace/multiset.rs) gives each child the signed difference of its left and right occurrence counts. For a candidate set of assumptions $S$, connect only endpoints with an admissible proof supported by $S$ that predates the parent edge. A pairing exists exactly when every connected component has zero sum. If a component has nonzero sum, every feasible extension must open an edge crossing that cut. Search keeps incomparable minimal extensions. This handles repeated children and sharing of premises across siblings without enumerating permutations. Frozen selectors remain concrete. As with other trace queries, exhaustion of the replay budget yields no support.

## Typed equality explanations and polynomial identities

When direct conversion of an ordered comparison fails, the graph bridge and typed checker share an [exact quadratic projection](../src/deduction/higher_order/quadratic.rs). They expand the difference and complete squares over the rationals. A zero diagonal with a cross term uses $4xB=(x+B)^2-(x-B)^2$, preserving both signs. The checker validates the real declarations of all original atoms, even those that cancel. A signed decomposition alone provides no inequality.

`graph::prove_typed_graph_candidate` reads concrete nodes and nominal bindings. It accepts positive literal integer powers and imports equality and order premises only after checking them in the supplied exact-real context. An exponent equated to an integer by a rewrite cannot stand in for the literal. The graph remains unchanged.

The [typed bridge](../src/graph/typed_bridge.rs) translates the built-in `evaluate_at(body, x, point)` as a lambda applied to the point. It checks the point in the outer scope and binds `x` only inside the body. Scoped node caching keeps shared syntax distinct under shadowing. The typed kernel checks the application before beta reduction. A premise must account for its original free real inputs even when reduction discards the point.

The typed search keeps a proof forest separate from the path-compressed union-find. Merging a smaller class into a larger one moves each child occurrence at most $\lfloor\log_2 N\rfloor$ times for $N$ interned nodes. Only parents of the retired representative need new signatures. Each forest link names a source equality or a congruence whose child paths predate that link. A path of $k$ links contributes $\lceil\log_2 k\rceil$ levels of transitivity. Reconstruction opens binders with fresh rigid variables. Replay caches conclusions only within the same assumption and variable scope at the same remaining depth.

The signature table retires obsolete keys and holds at most one entry per syntax node. Contracting input components leaves a forest of congruence links. When input cycles exist and the search budget permits, each intervening input path minimizes the number of edges, then the number of symmetry steps. Congruence links remain fixed, so the proof still depends only on earlier links. This local criterion gives no global bound on the size of the expanded proofs behind individual input edges. A [direct input link](../src/graph/higher_order/routes.rs) takes precedence over a longer path. When both orientations are present, the requested orientation needs no symmetry step.

When a real comparison involves applications, [equality exchange](../src/deduction/higher_order/search/equality/exchange.rs) assigns a fresh real variable to each distinct application. It derives a universally quantified implication, instantiates the variables with the original terms and supplies proofs of the required hypotheses. Arithmetic can request a congruence path between two results. Conversely it can prove arguments equal for calls whose heads already agree. Each productive round strictly reduces the number of classes over a fixed set of terms. For example, $x\le y$, $y\le x$ and $0<f(x)$ imply $0<f(x)+f(y)$ without assuming monotonicity. The search makes no injectivity assumption. Argument selection, arithmetic projection and replay remain bounded. The projection visits the newest hypotheses first. Only comparisons it can translate count toward the 24-premise arithmetic limit. The checker retains their original lexical indices.

For a proposed real equality with difference $p$, `Certificate::Polynomial` carries a `PolynomialIdentity` of the form

$$p^k \prod_j g_j^{e_j} + \sum_l w_l h_l^2 = \sum_i q_i f_i.$$

The checker replays the original equations $f_i=0$ and strict comparisons $g_j<0$, requires positive exponents and weights, and expands the identity over the rationals. A nonempty square sum requires all exponents to be even. Whenever all exponents are even, the checker also accepts a premise $f_i\le 0$ with a nonnegative constant multiplier. Thus $xy=xz$ and $0<x$ imply $y=z$ via $(-x)(y-z)=-(xy-xz)$. Replacing the strict guard with $0\le x$ invalidates this certificate.

Search generates only Macaulay rows connected to the target through shared monomials. It propagates cofactor weights backwards through the pivot operations after a successful reduction. For radical membership it also searches for a representation of 1 after adjoining $1-u_0p$ and $1-u_jg_j$. Clearing denominators removes the auxiliary inverses before replay. A rational Gram decomposition can supply new equations from a nonpositive sum of squares. Each vanishing component needs its own checked identity. Normalized real applications act as indeterminates. Exhausting the search budget leaves the request open. [Replay and scope cases](../tests/typed_algebra.rs)

## Joint witnesses for typed theorem application

When the conclusion leaves parameters open, the [guard search](../src/deduction/higher_order/search/application/join.rs) treats each conjunct as a relation of typed substitutions from local facts. Each row retains the source proof. A bit mask indexes rows by the scoped equality class of a parameter. Semijoins remove values unsupported by an incident relation. Cyclic constraints can survive this step without a global solution, so search branches on the smallest remaining domain.

Class equality guides search only. Each change of representative requires an equality explanation and a capture-safe substitution proof. The verifier checks the assembled derivation. The bit mask admits at most 64 rows per relation and ordinary application search remains available when this path cannot supply a proof.

## Creative telescoping over rational shift ratios

The parameter-free graph path for `zeilberger` searches orders $J=1,\ldots,6$. It reduces all shifts modulo a polynomial difference operator in descending degree. Keeping the exceptional resonant image as a separate column leaves at most $J+2$ residual columns. The numerator degree limit in $k$ is 256, with up to 64 specializations for reconstruction. The free-parameter path remains bounded at order two.

`zeilberger_certify_ratios` accepts exact bivariate ratios. Verification checks the zeroth shift, iterated shifts, commuting elementary shifts and the cleared telescoping identity. At degree at most $d$ in $n$, equality at $d+1$ distinct integers as polynomials in $k$ proves the identity. This certifies the summand relation. The finite support boundary conversion and the closed form returned by `definite_sum` still use numerical cross-checks.

## Check interchange and convergence

Use `Session::explain_measure_integral` and `Session::explain_disintegrated_integral` to inspect certificates. The corresponding `check_*` methods replay them against the exact request and current premises. `Session::explain_convergence` distinguishes ordinary, conditional and absolute convergence from the supported divergence conclusions. The selected theorem tells the host which prerequisite was used.

Tonelli checks measurable nonnegative integrands under the applicable sigma-finiteness premises. Signed Fubini checks absolute integrability. The supported models include dependent bounds, weighted and restricted products, counting and atomic factors, selected nonlinear joint singularities, and finite labeled joint laws with explicit posterior kernels. Other named measures require checked models or explicit premises, and analysis can remain open when there is no supported chart or comparison certificate. [Finite joint laws](../tests/joint_measure_source.rs) · [Measure tests](../tests/general_measure.rs)

### Symbolic constructor signatures

The manifest declares these requests with result type `Dyn<term>`. An assumption can remain undecided, a conditional can retain both suspended branches, and a requested integral can remain symbolic. `ite` tests numerical truth, `exact_ite` needs a decidable exact proposition, and `guarded` preserves the original computation when its replacement cannot be justified.

- A function or measure name in an analytic assumption is a `Symbol`, as is the argument of `measure_named`. Scalar domain predicates also accept literal numbers. In `assumption_geometric(f, first, lower, upper, coefficient, ratio)`, `first` is an integer.
- The second argument of `evaluate_at`, the interval integrals, `measure_integral`, the joint integrals and `measure_fiber` is a binding symbol. In `measure_integral(body, x, measure, lower, upper)`, `x` scopes both the body and the measure. Bounds can refer to outer coordinates.
- `measure_atomic` accepts a sequence of `measure_atom(point, mass)` terms. `finite_joint_measure(lower, upper, fibers...)` requires 1 to 64 fibers of the form `measure_fiber(label, x, measure)`. The checker verifies exact rational endpoints, labels, points and masses, and rejects negative masses. Matching a `Real` parameter alone provides no proof of exactness.

## Default-compute integration, PolySign, and diagnostics

- **Automatic SOS & Co-Graph Propagation**: During normal `Session::compute`, `Graph::derive_facts` infers polynomial signs via diagonal and sparse Gram SOS, `propagate_props` syncs `deduction::Context` decisions into the `Prop` co-graph, and `Conditional` collapses `exact_ite`/`guarded` via `deduction::try_case_merge`.
- **Default Interchange Kernels**: `DifferentiateIntegral` (fixed-interval & `ImproperLeibnizCertificate`), `SchwarzSymmetry` (mixed partial symmetry), and `LimitIntegralInterchange` (`MonotoneConvergenceCertificate` / `DominatedConvergenceCertificate`) fire automatically in `Tier::Reduce` when the required `deduction::Context` premises are present, recording `Judgment`s in the Trusted Proof Kernel (`deduction::kernel`).
- **Nonlinear Polynomial Sign (`PolySign`)**: Call `deduction::prove_sparse_poly_sign` (or `prove_poly_sign`) for SOS/CAD sign certificates with an exact sample when a rational counterexample is available.
- **Unified Diagnostics & Verification**: Use `Session::verify_judgment` to verify any `Judgment` against a `Context`, and `Session::diagnose_integral` to inspect structured `ProofDiagnostic`s (attempted strategies, minimal missing premises, counterexamples, or budget exhaustion). [Extreme proving tests](../tests/extreme_proving.rs) · [Extreme integration tests](../tests/extreme_integration.rs)

### Interchange premises and replay boundaries

Register these `Predicate::Custom` facts through `Context::assuming_predicate`. Names and argument order matter. The parameter is the first coordinate in $f(t,x)$ and $m$ names the measure. Automatic limit interchange handles $t\to+\infty$ on fixed finite intervals with `lebesgue`.

| Premise | Contract supplied by the caller |
|---|---|
| `C2Binary(f)` | Globally continuous second derivatives for mixed partial symmetry. `C1Binary` alone is insufficient. |
| `MonotoneIntegrableLimitFirst(f,m)` | Nondecreasing in the first parameter with a finite pointwise limit integrable on each compact interval. Measurability and nonnegativity are checked separately. |
| `DominatedLimitFirst(f,g,m)` | A pointwise limit and a named common integrable bound $g$ for $\lvert f(t,x)\rvert$ on every fixed compact interval. The checker also requires measurability of $f$. Automatic discovery requires this relation to be declared directly. |
| `UniformLeibnizFirst(f)` | Absolute convergence on fixed half-lines and the full line, with locally uniform convergence of the parameter derivative integral. The checker also requires `C1Binary(f)`. |
| `LinearOperator(op,c)` | The standalone linearity certificate requires the caller to guarantee extraction of scalar $c$ through this operator. |

Boolean arguments to constructors express host attestations. The receiving context must supply the premises above for replay. Use the original `Session::verify_judgment` for proofs containing integrals. Differential identities must reproduce the same method and primitive, so an equivalent alternative expression may be rejected. Standalone `Judgment::verify` accepts graph-independent proofs only. Closed higher-order statements use the empty theory. Use `higher_order::check` for proofs with declarations or hypotheses.

## Scoped matching and concrete claims

`ScopedPattern::match_term` reads only the given concrete term. An interchange claim must obtain its bound variable, integrand and endpoints from the same term. `ScopedPattern::search` backtracks across nested e-classes and commutative operands to propose candidates. A match alone cannot justify equality under a binder. If a later constraint fails, matching rolls back captures and tries other representatives within the same budget.

[Commutative matching](../src/graph/scoped_pattern/bag.rs) records reversible occurrence counts in linear space per operand list. When every hole has the same ordered dependencies and the spellings are fixed, a hole occurring $m$ times reserves $m$ copies of one alpha-equivalence key. For example, two pairs cannot consume multiplicities three and one. A nontrivial operand class in speculative search disables this filter so alternative spellings remain available.

`Graph::substitute_many` inserts each replacement verbatim. A binder blocks only keys that depend freely on its variable, only in the declared slots. For example, simultaneously substituting x ↦ a and y ↦ x in λx.(x,y) gives λu.(u,x) for fresh u. A matched compound key shields its descendants from further replacement.

See [local expansions](LOCAL_EXPANSIONS.md) for implicit curve annihilators, branch witnesses and local primitive checks.

## Exact solving and sampling

`cad(list(x^2-y), list(x,y))` returns nine samples. Projection retains coefficients that determine sign changes. If a polynomial loses degree or vanishes identically during lifting, both sampling and quantifier elimination rebuild the decomposition using Collins projection.

`diophantine(x+y+z-1, list(x,y,z))` represents all solutions with two independent integer parameters. The solver clears denominators and uses unimodular Bézout transformations to obtain a lattice basis. `diophantine(x^2+y^2-25, list(x,y))` returns twelve ordered pairs. The sum-of-squares algorithm enumerates conjugate factor assignments in the Gaussian integers for normalized norms that fit in an unsigned 64-bit integer.

`graph_isomorphic` uses joint colour refinement and checks candidate bijections exactly for up to 1024 vertices. A positive `graph_isomorphic_heuristic` result establishes only a necessary condition.

## Expansion and allocation limits

The order of `taylor`, `laurent` and `fourier_series` must be an exact integer from 0 through 512. This bounds the number of requested coefficients or harmonics. The input can contain higher powers. For example, `taylor(x^1000+x,x,0,1)` gives `x` and `coeff(3*y*x^1000+x,x,1000)` gives `3*y`. A single coefficient query scans sparse terms without allocating a dense array up to the highest degree.

For `ode_series` the requested degree must lie between the differential equation order and 60 inclusive. The symbolic matrix constructors `identity` and `zeros` accept at most 65,536 entries and each axis is bounded by 65,536 even when the other axis is empty. Requests beyond these limits produce domain diagnostics.

## Reading symbolic results

`degree(0,x)` and `degree(x-x,x)` have undefined degree and stay unevaluated, while `degree(5,x)` returns 0. Symbolic results containing `oo-oo`, `oo/oo`, `0*oo`, `1^oo` or `oo^0` also stay unevaluated. For these undefined cases, inspect `Answer::operator_diagnostics` or the binding diagnostic code `rssn.diag.domain`. Numeric requests cannot use 1 as a value for these powers.

`graph_min_cost_flow(g,s,t)` returns a pair of flow and total cost. On an undirected edge, augmentation in the opposite direction first cancels existing flow and refunds its cost. For example, sending the maximum flow between the endpoints of a single edge with capacity 5 and cost −1 gives `list(5,-5)`. [Public API regressions](../tests/symbolic_diagnostics.rs)

`find_extrema` returns concrete representatives. For `x^2*exp(y)`, the samples `(0, 1)` and `(0, -1)` both attain the minimum 0. To recover the entire line, use `solve(list(2*x*exp(y), x^2*exp(y)), list(x,y))`, which leaves `y` free. For `sin(2*x)`, `solve_general(2*cos(2*x), x)` gives `pi/4 + n*pi/2` for integer `n`. Even indices give maxima and odd indices give minima.

`crt(list(2,3), list(3,5))` returns the scalar 8. Use `crt_general` for a residue and period, including moduli with shared factors. With moduli 4 and 6, residues 1 and 3 give `list(9, 12)`. Residues 1 and 2 have inconsistent parity, so that request stays unreduced.

A float argument can produce a principal complex value, for example `sqrt(-4.0)` gives `2*I`. Read the resulting term with `Term::eval_complex` when a real scalar cannot represent it. The logarithm takes the base first, so `log(2, -1.0)` gives the imaginary value `pi*I/ln(2)` to floating-point accuracy.

`solve(x^3-1,x)` returns `list(1)` over the reals. When a rational polynomial has non-real roots, the resulting real list can be complete and still carry `rssn.diag.domain`. Check `Answer::operator_diagnostics` in Rust or `answer.diagnostic_codes` in Python. Use `solve_complex(x^3-1,x)` for all three roots. A repeated real root alone does not trigger the diagnostic.

For $a y'' + b y' + c y = f(x)$ with constant coefficients, the two Dirichlet conditions at $u$ and $v$ are dependent whenever $(4ac-b^2)(v-u)^2/(4a^2\pi^2)$ is a positive integer square. For example, $y'' + \pi^2 y = 0$ with $y(1/7)=0$ forces $y(8/7)=0$. Even a prescribed value of $10^{-9}$ is inconsistent. The exact resonance check leaves this request unreduced with `rssn.diag.singular`. Compatible data at resonance leave a free amplitude.
