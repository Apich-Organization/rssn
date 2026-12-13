# RSSN Implementation Reference

[English](ARCHITECTURE.md) | [简体中文](ARCHITECTURE.zh-CN.md)

The [system architecture manual](https://aevia.apich.org/architecture/03-rssn-engine?lang=en) covers RSSN in the context of Aevia and the registry. This reference documents the kernel internals.

**rssn** is built around one idea: **every symbolic operation is an identity transformation**. Operators such as `diff(f, x)` or `solve(eq, x)` are rewritten by rule sets on a hash-consed DAG with e-graph equivalence classes until an extractor selects the best equal term for the target *phase* (a closed form or a number).

Non-identity computations (time stepping, discretized fields, particle systems) live in `sim`, alongside plain numeric `kernels` shared by both halves.

```
 Rust users ──────► api ──────────────────────────────────┐
 C / C++ / Python ► ffi (C ABI over api + sim) ───────────┤
 hosts, plugins ──► kernel (dynamic call ABI, manifest) ──┤
                                                          │ request term + target phase
               ┌──────────────────────────────────────────▼───┐
               │ graph: hash-consed DAG + e-classes           │  op registry, patterns,
               │ scheduler (tiers) · extraction · dimensions  │  facts, numeric balls
               └───────┬──────────────────────────┬───────────┘
          rewrites +   │                          │  numeric witnesses
          kernels      │                          │
               ┌───────▼───────┐   ┌──────────────▼─┐   ┌──────────────┐
               │ rules/<domain>│──▶│ kernels/<area> │   │ sim/ (data,  │
               │ (identities)  │   │ (plain numerics│   │ not terms)   │
               └───────────────┘   └────────────────┘   └──────────────┘
                      io/ (parse, LaTeX, Typst, pretty, plot) · backend/ (compile, JIT)
                      dim/ (units, constants, unit systems — facade over graph::dim)
```

## Session-bound numerical adapters

The numerical registry publishes a Rust source path and a typed signature for each adapter. Reusable objects such as Taylor plans and certified continuation paths use session-owned handles. The callback layer restores the units of normalized estimates and tracks the number of host invocations independently from the solver budget. Parallel quadrature requires a Rust integrand implementing `Sync`.

The same manifest drives the Python, Julia, R and C++ generators. The local JSON snapshots are refreshed alongside the wrappers. Checked generation compares the wrappers without publishing new files.

## Module Map

| Module | Role |
|---|---|
| `graph` | Domain-free e-graph engine: `store` (hash-consed nodes, union-find classes, literal folding), `op` (open registry with `HEAVY`/`OPAQUE_ON_APPLY`/`COMMUTATIVE` flags, cost, binders), `pattern`/`subst`, `rule` (`RuleSet`, `Installer`), `schedule` (tiered Reduce → Normalize → Explore fixpoint with budgets/bans), `window` (local tree search), `extract` (`ClosedForm`, `SizeCost`), `facts` (assumptions, sign/integer analysis), `eval` (interval balls), `soundness`, and `dim*` (dimensional typing). |
| `rules` | One `RuleSet` per mathematical domain; `rules::standard()` installs all of them. |
| `kernels` | Plain numerical algorithms on `f64`, slices, and `ndarray`: quadrature, ODE/SDE/PDE (`pde.rs`, `pde/three.rs`), special functions, linear algebra (dense/CSR/BSR, Krylov, eigensolvers), FFT, optimization (`kernels::optimize`), finite fields, graphs, homology, Lie structures, `convex` (LP/QP/SOCP/SDP), `milp`, `glm`, `timeseries`, `survival`, `mcmc`, `control`, `meshgen` (2D/3D Delaunay), `cad` (STL/STEP, BSP CSG), `interpolate`, and `mp` (arbitrary precision). Checked APIs document validation; low-level constructors (e.g. `csr_from_triplets`) may panic on invalid shapes/indices ([docs/NUMERICS.md](docs/NUMERICS.md)). |
| `api` | `Session`, `Term<'s>` (`Copy` handle with overloaded operators), `Config`, `Answer`, `ComputeError`, `api::cache`, and `api::value` (`call_value`, `call_key`, `call_ho`, `fork`/`merge`, plugin registration). |
| `kernel` | Embedding surface: signature/type language, dynamic `Value` ABI, `CallCtx`/`OpError`, plugins/callbacks, `KernelManifest`, `bincode-next` codec, and `kernel::cdylib` (`plugin-cdylib`) ([docs/KERNEL.md](docs/KERNEL.md)). |
| `dim` | Public dimension/unit layer (`UnitDef`, `UnitRegistry`, CODATA constants, natural/Planck/atomic/geometrized systems), re-exporting `graph::dim` types. |
| `io` | Round-trippable text, LaTeX, Typst, Unicode pretty-printing, plotting, `.npy` (`npy`), `io::frame` (`DataFrame`, CSV, JSON), `io::parquet` (v1/v2 pages, nested lists/maps, Snappy/gzip/Zstd/LZ4), `io::hdf5` (superblocks 0/2/3, fractal heaps, v2 B-trees, chunked filters), and `io::netcdf` (CDF-1/2/5). Codecs treat file lengths/offsets as untrusted and return `Err` instead of panicking. |
| `backend` | `Backend` trait compiling closed forms to `Interpreter`, SSA tape IR, or Cranelift JIT (`jit`). `backend::device` provides typed kernel IR, CPU devices, wgpu (`gpu.rs`, `f32` and double-single `f64` in `ds.rs`), WGSL/GLSL/OpenCL/CUDA/Metal emitters, launch fusion (`plan.rs`), and array programs ([docs/BACKENDS.md](docs/BACKENDS.md)). |
| `sim` | Time stepping, fields, and particles: FDM/FEM/FVM/BEM, CFD, MD, SPH, spectral, multigrid, `fem_triangles`, `gas_dynamics`, `integrators`, Ising, and `sim::dimensional` (`[nx]`/`[nx, ny]`/`[nx, ny, nz]` kernels). `sim::scenario::run(name, json)` is the uniform entry point; `sim::schema::catalog()` describes all scenarios. |
| `ffi` | Small C ABI over `api`, `kernel::manifest`, and `sim::scenario`; cbindgen generates `rssn.h`/`rssn.hpp` (`bazel run //:refresh_headers`; [docs/BUILDING.md](docs/BUILDING.md)). |
| `prelude`, `constant` | `use rssn::prelude::*` convenience re-exports; build metadata and mathematical constants. |

### Rule Sets

Standard sessions share an installed rule template and immutable manifest for the current unit-registry revision while keeping private term graphs, native-object stores, and answer caches. `rules::standard()` installs:

- **Core algebra & analysis**: `arith`, `elementary`, `calculus`, `poly`, `solve`, `ode`, `linalg`, `sparse_symbolic` (modular determinants, Dixon lifting, Wiedemann), `holonomic` (D-finite equations/identities), `geometry`, `complex`, `number_theory`, `combinatorics`, `logic`, `special`, `stats`, `transforms`.
- **Numerical operators** (`numeric` sub-modules in `src/rules/numeric/`): `bridge.rs`, `decomp.rs`, `functions.rs`, `ode.rs`, `resample.rs`, `solvers.rs`, `special.rs`, `transform.rs`, `conic.rs`, `milp.rs`, `glm.rs`, `timeseries.rs`, `control.rs`, `survival.rs`, `mcmc.rs`, `mesh.rs`, `mp.rs` ([docs/NUMERICS.md](docs/NUMERICS.md)), plus generated dynamic-ABI families (`numerical_vector`, `numerical_stats`, `numerical_special`, `numerical_matrix`), `numerical_callback` ([docs/NUMERICS.md](docs/NUMERICS.md#callback-driven-solvers)), and `sde`.
- **Applied math & physics**: `variational`, `pde`, `functional`, `physics`, `physics_quantum`, `optimize`, `verify`.
- **Discrete & abstract algebra**: `discrete` (graphs, finite/permutation groups, homology, coding, crypto), `rewriting` (Knuth–Bendix), `lie`, `lie_structure`, `geometric_algebra`.
- **Units & utilities**: `units`, `radicals`, `cse`.

Each rule set defines **operators**, guarded **rewrites**, **definitions**, **kernels** (returning `Equal`, `Pinned`, `Approx`, or `Pass`), and operator **attributes** (dimensions, signatures, lowerings, integral tables).

Number-theoretic kernels use a two-tier design: a `u64` word-sized fast path (`kernels::modular` Montgomery/Barrett/NTT) and a generic exact path over the same `Domain` interface, differentially tested against each other. Heavy algorithms (Risch–Bronstein/Risch–Norman, Hermite reduction, Meijer G, Gosper, Zassenhaus/Kronecker factorization, Gröbner/F4/F5/FGLM/CAD, ODE/PDE solvers, quadratic sieve, Schreier–Sims/Todd–Coxeter, `kernels::permgroup`) are implemented as kernels that write results back as equalities. The multiple-polynomial quadratic sieve schedules each modular root in the next 32 KiB tile it hits. Scoring and exact trial division reuse the same arithmetic progression. Each polynomial contributes its full and partial relation counts across all tiles, including the final short tile.

## Phases

- **`Target::Symbolic`**: Extracts with `ClosedForm` (no heavy operators remaining). If none exists, returns the smallest term with `reduced = false`.
- **`Target::Numeric { tolerance }`**: Evaluates the best term, falling back to a kernel's numeric witness (interval ball). Approximate numbers are never mixed into the e-graph as exact.

## Sessions, Isolation, and Concurrency

Each `Session::compute` call clones the rule-configuration template graph, imports the request, runs the engine on the clone, and imports only the answer back. `Session` is single-threaded (`RefCell`); use `Session::fork` / `Session::merge` across threads, or `TermRef` (`Copy + Send + Sync`) in bindings.

- **Caching (`api::cache`, `CachePolicy`)**: Answers are memoized by request node, template, and result-relevant `Config` fingerprint (wall-clock timeouts are not cached). Opt-in **lemmas** cache closed forms of heavy sub-requests. Registering a plugin or unit clears both tables.
- **Batching (`Session::compute_all`)**: Snapshots hits/lemmas at entry, runs misses on worker clones (at most 2 private jobs per Rayon worker), and imports answers in input order. `execution` honors `RAYON_NUM_THREADS`; `kernels::reuse` pools bounded FFT plans and scratch buffers.
- **Incremental Matching & Indexing**: Classes track `Graph::touched` epochs so depth-`d` rewrites and window passes skip unchanged subgraphs (`RSSN_FULL_SEARCH=1` disables skipping). `Engine` builds a `TierIndex` once per program, lazily indexes operators for inspection, and memoizes `Graph::facts`, `looks_reduced`, and failed window cells by graph revision. For a commutative window with at least 16 operands, a binary rewrite that repeats a variable can reject impossible placements before backtracking. The matcher indexes candidate bindings by their source operand. It also accounts for a trailing variable that absorbs several children. A fingerprint collision only admits extra candidates for the exact matcher.
- **Parallel Tiers & Profiling**: `Engine::apply_tier` searches rewrite batches in parallel (from 512 candidate nodes) and commits serially in deterministic order. Opt-in two-phase kernels (`Kernel::two_phase`) prepare work, run `PreparedWork` in parallel, and commit in node order. Set `RSSN_PROFILE_RULES=1` for per-rule accounting (`graph::profile`, `examples/engine_timing.rs`).
- **Cancellation**: Runs terminate at a fixpoint, budget limit, or cooperative `rssn::cancellation` checkpoint.

## Scoped deduction and integration decisions

The [symbolic reasoning guide](docs/SYMBOLIC_REASONING.md) shows the public entry points. The [recursive integration design](docs/RECURSIVE_INTEGRATION.zh.md) records the mathematical scope of the exact solvers and their certificates.

`deduction::Context` holds exact-real premises, scalar domain declarations and analytic declarations. The legacy `Config::assume` entry contributes declarations with explicit sources to that context. A separate checker reconstructs bounded propositional coverage, checks analytic implications and replays the arithmetic and domain certificates. A `Session` installs the context in its private request graph and includes it in the answer cache key. Scope-sensitive definitions are exposed before the graph assigns fresh identities to shadowing binders. Operators such as differentiation and Taylor expansion declare the coordinates they vary. The request keeps domain declarations and projects pointwise premises onto the independent coordinates.

`Session::compute_with_support` can trace the chosen result back to its concrete source. The checker records the premises used in each derivation and the finite real inputs required by the original syntax. The trace follows checked equality steps, their congruences, and the window rewrites that were committed. Case and box assumptions are discharged in the theorem instances that introduced them. A result whose trace is incomplete carries the full request scope.

`ScopedPattern::match_term` checks which binding positions a capture may use. Each symbolic `exact_ite` arm imports its syntax into an isolated graph with the appropriate premise. Extraction keeps the arm under its guard and confines its equivalences to that graph. Lazy selectors keep their concrete syntax through congruence and extraction. `ite` evaluates a numeric selector with binary64 arithmetic. `exact_ite` evaluates a proposition in the exact-real model and `guarded` uses its original expression when the proposition is unknown. The fixed-interval differentiation rule and the termwise integration rule use the same matchers and theorem checkers as `Session::explain_integral_interchange` and `Session::explain_series_interchange`. For a series, the checker uses continuity, a uniform geometric majorant and certified endpoint containment.

For composed integrands, regularity certificates retain the concrete expression, abstract the varied coordinates by lexical slot and check every partial operation over a box. The scheduler admits the original syntax and independently verified derived terms into this proof path. Built-in operators carry their analytic interpretation at registration. A fixed-interval derivative requires an open parameter neighborhood containing the point in question. Point premises can establish membership of that point. The proof checks the integrand separately on the neighborhood. A series with a geometric factor may use a continuous, uniformly bounded amplitude in both coordinates, including `sin(k*t)/(1+t^2)` on a compact integration interval. For an alternating series the proof checks the absolute ratio and requires a nonzero ratio when a negative power occurs. Two definite integrals with independent bounds can change order when the original integrand is continuous on the compact rectangle. The graph can expose a product of univariate integrals when the factors separate. The composed theorem diagnostics report the failed domain or regularity prerequisite.

LIR frontends can state a binary64 class requirement at an instruction. The backend checks it against the emitted control flow, including arguments passed to join blocks. The classes distinguish finite intervals on either side of ±1, the endpoints, signed zeros, infinities and NaN. This lets a branch prove the open or closed domain of an inverse function. Boolean facts refer to the value that was compared, so later register assignments cannot inherit them. The check starts with unrestricted register values across loop back edges. An unsupported or unproved requirement leaves the frontend free to emit the implementation with its runtime checks.

Numeric evaluation visits the selected arm only. A `guarded` refinement chooses its candidate when exact evaluation establishes the guard at the given bindings. Otherwise the scheduler and evaluator use the original term. Condition checks evaluate finite binary64 bindings as exact rationals.

### Unified CERG–TPK Architecture (Default-Compute Integration)

Congruence repair freezes a partition for each wave of parallel probes. A finer proof partition indexes sibling justifications before the next wave. Only replay determines the premises and certification level of a result. The AC matcher filters operand injections and joins rigid shared variables before solving nested goals. [Invariants and complexity](docs/CONGRUENCE.md)

The deduction kernel and e-graph are fused into one closed loop during normal `Session::compute`:

```mermaid
flowchart LR
    Graph["Graph (E-Graph + Prop Co-Graph)"] -->|"Facts::derive_facts + SOS + Gram"| Facts["Revision-Cached Facts"]
    Facts -->|"schedule::propagate_props"| CoGraph["Prop True/False Co-Graph"]
    Ctx["deduction::Context + DecisionCache"] -->|"exact_condition / decide_predicate"| CoGraph
    CoGraph -->|"try_case_merge"| Cond["Conditional Kernel (exact_ite / guarded)"]
    CoGraph -->|"unlocks guarded rewrites"| Rules["Conditional Rules (abs, sqrt, atan, ln)"]
    Ctx -->|"DifferentiateIntegral / Schwarz / LimitIntegral"| Interchange["Default Calculus Interchange Kernels"]
    Interchange -->|"Judgment::from_operator_commutativity"| TPK["Proof Trace DAG (propose_judgment)"]
    Rules -->|"PolySignChecker (SOS/CAD) & ProofDiagnostic"| TPK
```

- **Polynomial SOS Fact Inference (`graph/deduction.rs`, `graph/facts.rs`)**: `Graph::derive_facts` runs bounded diagonal and sparse Gram sum-of-squares search on polynomial e-nodes whose leaves are known real, caching `POSITIVE`/`NONNEGATIVE`/`NEGATIVE`/`NONPOSITIVE` facts per graph revision so conditional rewrites (`abs`, `sqrt`, `atan`, `ln`) fire automatically.
- **Co-Graph & Branch Case-Merge (`graph/schedule.rs`, `deduction/branch.rs`, `rules/logic.rs`)**: `propagate_props` incrementally bridges `deduction::Context` into the `Prop` co-graph, and `Conditional` invokes `try_case_merge` to collapse `exact_ite`/`guarded` whenever the guard is decided or both arms share an e-class.
- **Default Interchange Kernels (`rules/calculus/interchange.rs`, `deduction/interchange_ext.rs`)**: `DifferentiateIntegral` (fixed-interval & `ImproperLeibnizCertificate`), `SchwarzSymmetry` (lexical-order mixed-partial canonicalization), and `LimitIntegralInterchange` (MCT/DCT) run in `Tier::Reduce`. `SchwarzSymmetry` and `LimitIntegralInterchange` implement `CertifiedKernel` and are installed via `Installer::certified_kernel` (`CertifiedKernelBridge`), which automatically verifies `Judgment`s and records certified proof-trace edges in the Trusted Proof Kernel (`deduction/kernel.rs`).
- **Unified Risch–Trager–Bronstein Tower (`rules/calculus/risch/`, `trager/`)**: Shares `TowerCache`, small-matrix `rref_small` / `modular_linear` Dixon lifting, `SpecialResidualRegistry`, and `Session::diagnose_integral`.

#### Proof dependencies and parallel commits

Let $S$ contain the lexical premises, domain declarations and real inputs needed by an equality. Several incomparable sets may suffice. Write $m$ for removal of strict supersets. Alternatives add as $m(A\cup B)$ and joint obligations multiply as $m(\{a\cup b:a\in A,b\in B\})$. Since $a\subseteq b$ implies $a\cup c\subseteq b\cup c$, removing dominated labels preserves optimal continuations. Choosing the cheapest child paths independently can lose shared premises. A congruence uses only child edges preceding it. Cache keys include both endpoints, the historical cutoff and remaining depth. Search and replay apply the same downward-closed filter for protected coordinates. The antichain may grow exponentially. Exhaustion or cancellation supplies no proof.

A rule matches consecutive shards of roots on a frozen graph. Each shard returns the matches and cost of complete roots only. A coordinator consumes the prefixes in order and resumes any unfinished tails with the remaining budget. The checker compares concrete terms, operator identities, arguments and current premises before staging a reason. The scheduler publishes the edge on commit. Judgment DAG replay deduplicates by object identity and checks independent certificates in parallel batches. Integration claims return to the owning session. A free-form composition name can group checked results but cannot establish a scalar proposition.

A match cap and a fuel budget have different retry semantics. The cap grows after a ban. Fuel stays fixed. On an unchanged symbolic graph, the scheduler advances to the earliest pending retry, preserving its logical iteration number. When every pending rule exhausted fuel in that same stationary round, it reports iteration exhaustion. An older ban may precede a graph change and must be reconsidered. Numeric propagation keeps its ordinary rounds.

The context lazily allocates eight independently locked predicate cache shards of at most 16 entries each. Routing hashes narrow the search and a hit requires full predicate equality. Scope projection, declarations and retained lemmas invalidate old decisions. Ground implications use a reverse index by conclusion. Breadth-first layers search for provable starting facts in parallel, resolving ties by registration order. Replay requires the base certificate and every registered edge in the chain.

For a sparse rational polynomial, square roots of positive even monomials form a candidate basis $z$. Each mixed coefficient $c_m$ is distributed among symmetric entries with $uv=m$ in proportion to the diagonal products, preserving $2\sum_{u<v}G_{uv}=c_m$. Independent vertices in the elimination graph form a diagonal block $D$. Remaining rows of $C-BD^{-1}B^T$ update in parallel, reserving the constant coordinate for last. Sign inference requires exact reconstruction from nonnegative weighted squares and a checked constant bound. Basis selection is incomplete and may leave the problem to CAD.

`Installer::scoped_theorem` registers a binder-aware pattern, template and optional conditions for bounded search. Installation validates the schema. Each application constructs capture-free terms and derives the proposed equality from independently checked exact-real, substitution or congruence evidence. The search can try lower-cost e-class representatives with a matching operator head and replay a certified path to the original operand. Calculus interchanges also publish edges after their own checkers replay the theorem. Ordinary rewrites carry a separate dependency trace. Aevia publishes the same schemas from literal `@rule` declarations with `verified = true`.

The measure layer checks finite products of interval measures. `lebesgue_integral` and `counting_integral` preserve extended-real semantics and distinguish continuous variables from integer axes. Tonelli checks joint Borel measurability and nonnegativity. The signed form of Fubini uses finite-product boundedness, a declaration of absolute integrability, or a replayed absolute convergence comparison. The convergence checker covers a finite core, real or integer tails and supported singular finite endpoints of improper integrals. It can certify pointwise domination and rational tail bounds using exact rational-polynomial, exponential or geometric comparisons. One-dimensional signed convergence uses Dirichlet and Abel certificates for supported oscillatory integrands or summands. Ordinary convergence, conditional convergence, absolute divergence and ordinary divergence have separate conclusions. [Tao, Measure Theory §1.7.4](https://terrytao.wordpress.com/wp-content/uploads/2012/12/gsm-126-tao5-measure-book.pdf#page=218)

Applying a formal calculus result preserves any unresolved operator's varied coordinate. `evaluate_at` binds that coordinate until the inner operation can run. When the result already permits capture-free substitution, application uses the substituted term directly.

`Session::analyze_integral` and `analyze_elementary_integral` distinguish a verified primitive, an exact partial reduction, a certified obstruction, and an unresolved request. On certified independent towers of rational primitives and exponentials of rational functions, normal residue reduction and a coupled Risch differential equation solver can certify obstructions. The algebraic path performs Trager reduction and checks its residue claims over the supported extensions. The constant-residue renderer uses exact real root isolation for complex conjugate pairs and removes spurious arctangent branch jumps on rational base charts. Work limits and unsupported extensions yield unresolved or partial outcomes. [Bronstein](https://doi.org/10.1007/b138171) · [Trager](https://hdl.handle.net/1721.1/15391) · [Rioboo's arctangent method](https://www.csd.uwo.ca/~mmorenom/Publications/Symbolic-Numeric-Integration-of-Rational-Functions.pdf)

For algebraic coefficient fields, a basis connection turns an exponential mode into a rational linear differential system. Exact elimination and local pole bounds, including the place at infinity, bound the rational solution space. The solver checks the recovered vector in the original coupled system. Polynomial evaluation nodes keep the rendered number-field polynomials and rational chart substitutions compact through symbolic normalization, differentiation and numeric evaluation.

An independent primitive over the algebraic coefficient field can also sit below an exponential extension. When the outer logarithmic derivative is a polynomial of positive degree in that primitive, each exponential mode uses normal finite-place Hermite reduction and an infinity degree bound to recover its coefficient or certify an obstruction.

An explicit `root_of` with variable coefficients enters the same differential quotient field when the curve and branch are supported. Curves with a rational projection of the form `A(y)*x + B(y) = 0` can reuse rational reduction in the `y` coordinate. On other supported curves, a nonzero solution of a homogeneous differential connection supplies a logarithmic candidate that the quotient checker verifies. The special-function path uses exact changes of argument, residue reduction and Kummer moments to handle selected exponential and oscillatory phases.

On smooth hyperelliptic curves over `Q` with rational residues, the Trager path constructs the divisor over the normalized finite places and at infinity. Two good reductions in distinct residue characteristics give a multiplier that annihilates torsion in the Jacobian. An exact Riemann–Roch computation then constructs a logarithmic argument for the multiplied divisor or proves the relevant space has dimension zero. A principal divisor leaves a residual differential to check, which can still obstruct elementary integrability.

The same divisor test applies to supported smooth plane models with rational residues. Their certificates retain the normalized defining equation, the differential, the two selected reductions and the zero-space proof. Replay checks these data for the requested `root_of` differential without searching for another pair of primes or a principal multiple.

For a rational hyperexponential or a conjugate Fourier pair, an obstruction carries a linear functional over `Q` or `Q(i)` that annihilates every column of the pole-bounded differential equation and takes a nonzero value on the right-hand side. Replay reconstructs the rational equation and its degree bounds, then checks the functional on the columns directly. Aevia's RSSN adapter replays the same certificate on its session-owned term handles.

## Embedding: `kernel` and `dim`

Hosts inspect `Session::manifest` (deterministic, hashable catalog of operators, signatures, units, constants, and capabilities) and invoke operators via `Session::call_value`, `call_key`, or `call_ho`. Every operator requires a typed signature or `DynamicReason` (`bazel run //:signature_audit`). Signatures are supplemented from test traces (`signatures.witnessed.json`) and reviewed overrides (`signatures.overlay.json`); `build.rs` requires both.

`kernel` and `dim` are modules rather than separate crates because they share the expression graph, operator table, and dimension arena without `pub(crate)` shortcuts. See [docs/KERNEL.md](docs/KERNEL.md) and [docs/NUMERICS.md](docs/NUMERICS.md).

## Diagnostics

When an evaluator declines arguments, the engine leaves the call unreduced. `kernel::diag` surfaces the reason without affecting reduction:

- Evaluators call `diag::fail(kind, arg, ...)` (or `rules::numeric::bridge` helpers), recording `Diag { op, arg, kind, message }` in a **thread-local collector** only when active.
- `Session::apply_diag` and `Session::explain` re-run the unreduced call on the calling thread under `diag::capture`.
- Table-driven numeric operators (`rules::numeric::TABLES`) record exact argument/kernel findings; heavy operators derive `Arity`, `Shape`, `Symbolic`, or `Unsupported` via `diag::classify`. `From<Diag> for OpError` maps findings to `OpError::HostDiagnostic` (`rssn.diag.<kind>`).

## Arbitrary Precision

`graph::number::Number` holds only integers, rationals, or `f64` doubles. Arbitrary precision is a value-level facility in `kernels::mp`:

| Layer | Contents |
|---|---|
| `kernels::mp::real` | `Real` (`mant * 2^exp`) computed exactly in `BigInt` and rounded once per operation (`Round`). |
| `kernels::mp::funcs` | Transcendentals (`exp`, `ln`, trig/hyperbolic, `pow`, `cbrt`, `hypot`, etc.) returning rigorous `Ball` enclosures, plus cached integer-series constants (`pi`, `e`, `ln 2`, `sqrt 2`, golden ratio). |
| `kernels::mp::decimal` | Exact decimal I/O; renders a `Ball` only when both endpoints round identically. |

`rules::numeric::mp` (`mp_eval`, `mp_ball`, `mp_to_float`, etc.) carries values as **decimal string literals** in the term graph so high-precision values hash-cons and cache without altering `Value` or the engine. `mp_eval` raises precision via Ziv's strategy up to `MAX_BITS` (~9,800 decimal digits, exponent capped at `2^18`).

## Dimensions

`graph::dim` types every scalar term with exact rational or rational-function exponents (`x^n`, `x^(a+b)`, `x^(1/n)`), unifying unknown symbols and polymorphic plugin signatures (`dim_signature`). Every standard operator must attach a `DimRule`. `Advisory` mode records conflicts in `Answer::diagnostics`; `DimensionMode::Strict` raises `ComputeError::Dimension`; `Config::bypass_dimension_checks` disables checks ([docs/DIMENSIONS.md](docs/DIMENSIONS.md)).

## Compiled Evaluation and the JIT

`backend::current()` resolves `backend::with_backend` → `backend::set_default` → `Interpreter`.

- **Tape IR (`backend::tape`)**: Lowers terms to an SSA tape (constant-folded, DCE, structurally hashed) running over `f64`, dual numbers (forward/reverse autodiff and Hessian-vector products in `tape::autodiff`), and outward-rounded intervals. `Tape::eval_columns` processes up to 256-row blocks.
- **Cranelift JIT (`backend::jit`, feature `jit`)**: Compiles tapes to `fn(inputs, params, out)` cached by structural hash and manifest/target key; `TieredBackend` interprets first and compiles in the background. `unsafe` is confined to `abi` and the two call sites.
- **LIR (`backend::lir`, `backend::lir_jit`)**: Typed register machine with control flow for native row loops, `device::native`, and Aevia's `@jit` functions ([docs/BACKENDS.md](docs/BACKENDS.md)).
- **Callers**: Quadrature, infinite sums, `odeint`, `nminimize`, `chebyshev_approx`/`rational_approx`, numeric solvers, and `Term::compile`.

## C Interface

`src/ffi` (`term.rs`, `compute.rs`, `manifest.rs`) exposes a handle-and-JSON/`bincode-next` C ABI (`uint32_t` term handles per session, `rssn_term_apply`, `rssn_compute*`, `rssn_manifest_*`, `rssn_sim_run`). Guarded entry points catch unwinding panics under the `ffi` profile and return `RSSN_STATUS_PANIC`. See `examples/c/smoke.c` and [docs/BUILDING.md](docs/BUILDING.md).

## Extending rssn

- **New operator/domain**: Add a `RuleSet` via `Config::with` or `Session::with_rules`, including a `DimRule` and `Signature` (or `DynamicReason`).
- **External plugin**: Register via `Session::register` or `plugin-cdylib` ([docs/KERNEL.md](docs/KERNEL.md)).
- **Integral forms / Lowerings / Backends**: Extend `rules::calculus::IntegralTable`, attach `backend::Lowering`, or implement `backend::Backend`.

## Lint Policy

`src/lib.rs` denies `clippy::all`, `pedantic`, `nursery`, `unwrap_used`, `expect_used`, `indexing_slicing`, `arithmetic_side_effects`, `single_call_fn`, and `missing_docs`, with documented scientific-code allowances (`suboptimal_flops`, `cast_precision_loss`, `many_single_char_names`, `similar_names`, `tuple_array_conversions`, `needless_range_loop`, `unreadable_literal`, `excessive_precision`, `while_float`, and base cast lints). Local `#[allow]`s require a justification comment.

## Testing

- **Unit & soundness tests**: Per-module unit tests, `graph::soundness` (`no_standard_rewrite_is_refuted`), `graph::proptests`, and `graph::dim` coverage scanners.
- **Integration suites (`tests/`)**: `tests/kernels.rs`, `tests/sim.rs`, `tests/dimensions*.rs`, and `tests/coverage_*.rs` (`coverage_algebra`, `coverage_api_complex`, `coverage_numeric_a`, `coverage_numeric_b`). GPU tests in `src/backend/device/tests.rs` require `--features gpu-wgpu` and an adapter.
- **Generated bindings & benchmarks**: `bazel test //:generated_sources_check_test //:contracts_test` ([tools/rssn-api-gen/README.md](tools/rssn-api-gen/README.md)), `bazel run //:benchmark -- engine`. See the [build guide](docs/BUILDING.md) for fast filtered runs.

## Where to Read Next

| Document | Subject |
|---|---|
| [README.md](README.md) | Features and quick start |
| [docs/KERNEL.md](docs/KERNEL.md) | Embedding kernel: manifest, dynamic ABI, plugins, units |
| [docs/DIMENSIONS.md](docs/DIMENSIONS.md) | Dimension algebra, inference, and embedding API |
| [docs/BACKENDS.md](docs/BACKENDS.md) | Execution backends, devices, GPU precision and simulation acceleration |
| [docs/NUMERICS.md](docs/NUMERICS.md) | Numerical operators, callback-driven solvers and per-domain conventions |
| [docs/BUILDING.md](docs/BUILDING.md) | Toolchain, targets, artifacts, release and benchmarks |
| [CONTRIBUTING.md](CONTRIBUTING.md) | Workflow and checks |
