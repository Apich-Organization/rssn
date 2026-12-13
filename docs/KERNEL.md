# The embedding kernel

[中文](KERNEL.zh.md) · [Dimensions and units](DIMENSIONS.md) · [Numerical operators](NUMERICS.md) · [Execution backends](BACKENDS.md)

RSSN exposes two embedding modules. They share the graph, operator table and dimension arena.

| Module | Interface |
|---|---|
| `rssn::kernel` | Manifest, dynamic values, signatures, plugins, codecs and structured results |
| `rssn::dim` | Dimension terms, dimension arena, unit registry and physical constants |

This guide defines the contracts a host programs against: what a manifest promises, how a call is resolved, how host code enters a computation, and what crosses the C ABI. Operator-level numerical conventions are in [NUMERICS.md](NUMERICS.md).

## Contracts

### Encodings

`kernel::codec` is the only place that turns a value into bytes, and it always uses `bincode-next`:

* `encode_binary` / `decode_binary` — native deterministic bincode-next 3.2, for hashing and for storage. The same value always produces the same bytes.
* `encode_cbor` / `decode_cbor` — deterministic CBOR, for interchange.
* `digest` / `short_digest` — BLAKE3 over the deterministic encoding.

`KernelManifest::to_json` and the C ABI's JSON accessors provide inspectable metadata and results. The build embeds the required `signatures.overlay.json` and `signatures.witnessed.json`; edit the overlay to declare a stronger contract, regenerate the witnessed table from replayed evidence, and note that missing files fail the build. [Build guide](BUILDING.md#required-build-inputs)

Rust hosts with Serde types can also use `encode_deterministic` and `decode_deterministic`. The native and Serde encoders share the deterministic binary format for the supported kernel records. The native decoder expects one complete value. Deterministic CBOR uses the self-describing Serde representation.

### Operator identity

An operator is described once, by `OpDescriptor`, and that description becomes:

* a `Signature` (declared, from `signatures.overlay.json`, or inferred);
* an `OpKey` — `(rule_set, name, signature_hash)` — which is stable across builds and registration orders;
* an `OpInfo` in the manifest.

```rust
let session = rssn::Session::new();
let manifest = session.manifest();
let sin = manifest.op("sin").expect("sin is a core operator");
assert!(!sin.overloads.is_empty());
let key = &sin.keys[0];                 // cache on (manifest_hash, key)
```

Every field of an `OpInfo` is filled for every operator, because a host that generates an interface cannot special-case a hole. Two of them have defaults when a registration says nothing:

* `category` — the family a host groups operators by. A registration may name a finer one (`.category(..)`); otherwise it is the rule set's name, so `category` is never empty.
* `since` — the release an operator appeared in. It is empty when the registration does not record one; a host must read an empty value as "unrecorded", not as "unreleased", and `stability` is what says whether an operator is settled.

`doc`, `doc_source` and `doc_path` — the description, where it came from, and the function whose rustdoc supplied it — follow the rules in [documentation provenance](#documentation-provenance). `tests/manifest_completeness.rs` states these invariants and fails on an operator that violates one.

### Signature derivation

The kernel uses explicit declarations first and reviewed overlays second. When neither exists, it derives a baseline signature from the registration using the following rules.

| The operator declares | Therefore |
|---|---|
| a scalar evaluator (`eval`) | `n` reals in, a real out |
| `OpFlags::PREDICATE` | the result is `Bool` |
| a `Binder` at index `k` | argument `k` is the bound `Symbol` |
| `Arity::Variadic` | the last parameter repeats |
| `OpFlags::LEAF` | no call signature; a `dynamic_reason` instead |

The derivation also provides a symbolic contract with `n` term arguments and a term result. A derived scalar evaluator can therefore accept both a number such as `sin(0.5)` and a symbolic expression such as `sin(x)`. Explicit declarations and overlays define their own overload sets.

`SignatureSource` says where a signature came from: `Declared` (the rule set wrote it), `Overlay` (a human corrected it in `signatures.overlay.json`), `Derived` (the rules above), `Witnessed` (derived, plus overloads the engine was seen to satisfy), or `None`.

The standard manifest requires a declaration, a reviewed overlay or replay evidence for each operator. After regenerating the table, run `bazel test //:witness_test` and `cargo test --test manifest_completeness --test signature_overlay`. Replay rejects missing overloads and obsolete evidence. The integration tests also compare the source table, embedded table, and exported examples and signatures, including result refinements. The `mode` result stays symbolic because a tie yields `None`. Both graph canonicalization operations accept directed and undirected graphs and return a pair of integer tensors of ranks one and two. The Aevia bridge exposes those fields as `order` and `adjacency`. For `poly_eval` the point is mandatory, and the remaining coefficients have the same scalar type.

A finite trace cannot establish how many optional arguments an operator accepts. Every variadic registration needs a declaration or a reviewed overlay. For example, `exp_map(A, n)` uses an integer Taylor order, `lorenz` accepts zero or three parameters, and PDE solvers accept a third argument grouping the conditions. When two overloads accept repeated arguments, the coherence check compares their fixed prefixes at the first shared arity and checks one additional repetition if both accept it. All later positions repeat the same pair of types.

The overlay is the type source for operators whose rule set declares no signature, and only for those: a declared signature wins, so an overlay entry for an operator that already declares one would be dead weight that silently disagrees with the code the day the declaration changes. The file therefore holds exactly the operators the manifest reports as `overlay`-sourced, and `tests/signature_overlay.rs` fails when the two sets drift apart in either direction — an entry for an operator that is not registered, or an entry the manifest never reads.

### Witnessed signatures

For operators such as `factorint`, a registration that supplies only arity derives the broad symbolic contract `(Term, ..) -> Term`. Evidence from successful graph computations can give a more specific result.

`kernel::sort` closes the gap with evidence the engine already produces. A finished run leaves a request such as `factorint(360)` in the same equivalence class as its answer `list(list(2, 3), list(3, 2), list(5, 1))`; that class is a typing judgement. The module

1. defines a small lattice of **sorts** (`Int`, `Rat`, `Float`, `Sym`, `Expr`, `Bool`, `Prop`, `Obj<name>`, lists with a rectangularity flag, tuples) with a join, and classifies any e-class into one using only what the graph states (literals, list constructors, the `PREDICATE` flag, a non-scalar dimension rule);
2. with `RSSN_SORT_TRACE=<file>` set, logs one *fact* per operator application at the end of every top-level run: operator, argument sorts, result sort, and the call that showed it;
3. `signature-mine` treats the log as a source of *calls*, not of truths (a test may have loaded only some rule sets, and an application is never evidence about itself: `gcd(12, 18)` alone in its class says nothing about `gcd`). It runs every distinct call again on the full engine, keeps the ones that are answered, clusters them by the kinds of their arguments and joins each cluster (anti-unification);
4. **probes** each candidate: the numbers in its witnesses' reduced arguments are shifted, shapes kept, and the call is run again. This stops `sin(0) = 0` from typing `sin` as `(Int) -> Int`, or one matrix of perfect squares from typing `matsqrt` as integer-valued; with fewer than three facts and a symbolic argument, exact number leaves of the result are widened to expressions as well;
5. keeps a signature when it says something about the *answer* and its parameter list is comparable with, or disjoint from, every other overload of the operator. One whose parameters equal an overload the registration already states is kept as a **refinement** of that overload's result (`holonomic_zero: (Term, Term) -> Bool` next to the symbolic contract), listed separately in the manifest and taking no part in resolution.

The recorder retains the two shortest distinct examples per operator, arity kind, argument sorts and result sort, breaking ties by spelling. The miner applies the same selection when it merges logs, so input order cannot affect the sample. Malformed lines and empty replays fail before writing. When replacing `signatures.witnessed.json`, the miner also checks that every operator without a reviewed contract still has replay evidence. It writes the replacement to a sibling file and renames it after a successful flush.

```text
bazel run //:refresh_witness   # collect the corpus and regenerate the table
bazel test //:witness_test      # replay the checked-in witnesses
```

The required `signatures.witnessed.json` table is generated and versioned. The manifest records `signature_source: witnessed`, the source of each overload in `overload_sources`, sharper results in `refinements`, and replayable calls in `witnesses`.

What a witnessed signature promises is what a gradual type promises at a dynamic boundary. It is evidence, not a totality proof: the parameter side may be narrower than what the operator accepts (the symbolic contract stays as the most general overload, so nothing becomes uncallable), and a host must validate the result it decodes. Overload sets stay unambiguous by construction: a witnessed signature is kept only when its parameter list is comparable with, or disjoint from, every other overload (`sort::coherent`), and the overload matcher breaks a tie between comparable overloads by pointwise dominance.

### Documentation provenance

`doc` is markdown, `doc_source` says where it came from, and `doc_path` names the public function whose rustdoc completed it. A registration states the function it exports in `rust_path`, which is the path a host would name the item by; the harvest records the path the item is *defined* at. Three cases bridge the two, and each requires a unique candidate — a description that might belong to another function is worse than none:

1. the same path;
2. the same path with the generic arguments of its types removed (`FdMode<F>::parallel` against `FdMode::parallel`);
3. the same last two segments, or the same name in a submodule of the named module, when exactly one documented function matches — which is what makes a `rust_path` that names a public re-export (`crate::sim::md_engine::FlexibleBarostat::energy`) find the item defined in `md_cell`.

For a scalar callback without an explicit Rust path, a same-name match must also belong to its rule set or category. This keeps the documentation for ordinary `acos` distinct from the multiprecision enclosure. A registration that wrote its own description keeps it; the rustdoc is appended when that description is thin, so `doc_source` stays `declared` and `doc_path` stays empty only when the operator's own text is what a host reads.

### Dynamic operator reasons

Every operator is either typed or explained. The explanation is a `DynamicReason`:

| Reason | Meaning |
|---|---|
| `request` | reduced by rules; the result type is whatever the rule that fires produces |
| `variadic` | the arity is not fixed |
| `fully_polymorphic` | it accepts any type |
| `shape_dependent` | a container whose shape depends on the arguments |
| `opaque_payload` | it carries host data the kernel does not interpret |
| `not_yet_specified` | a declaration is missing; the audit treats this as a defect |

The signature audit in `bazel test //:contracts_test --test_output=all` reports the live operator counts by signature source. Its exit status is nonzero if an operator has neither a signature nor an accepted reason.

### Determinism

A manifest built from the same operator table and the same rule sets is byte-identical, in any process, in any registration order. The mechanism:

* every list in the manifest is sorted and deduplicated;
* no ids, addresses, timestamps or hash-map iteration orders appear;
* `manifest_hash` is BLAKE3 over the deterministic encoding of the manifest with the hash field zeroed.

A host keys caches on `(manifest_hash, OpKey, target)`.

### Semantic contracts

`Session::operator_contracts` exposes the semantic contract catalog. A plugin attaches an `OperatorContract` to a registered overload through `register_operator_contract`. Predicates refer to actual arguments, results and supported function properties. A condition on a guarantee limits when that guarantee applies. Pinned and dynamic calls check the same contract, and only verified facts can be used as evidence in a later transformation. The catalog describes mathematical premises alongside the ordinary overload signatures. [Scoped reasoning guide](SYMBOLIC_REASONING.md)

## Calling an operator

```rust
use rssn::kernel::{CallCtx, OpError, Value};

let session = rssn::api::Session::new();

// By name, with values.
let value = session.call_value("sin", &[Value::Float(0.5)], &CallCtx::new())?;

// An answer that does not reduce comes back as a handle to a term.
let x = Value::Symbol("x".to_owned());
let derivative = session.call_value("diff", &[x.clone(), x], &CallCtx::new())?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

`CallCtx` carries the target (symbolic or numeric), the budget, the dimension mode, assumptions, symbol bindings, substitutions, host callbacks, and an optional trace. It is read-only for the operator being called; only the trace is appended to.

Errors are structured, not strings:

```rust
use rssn::kernel::{CallCtx, OpError};

let session = rssn::Session::new();
match session.call_value("sin", &[], &CallCtx::new()) {
    Err(OpError::Arity { expected, got }) => { /* ... */ },
    Err(OpError::UnknownOp(key)) => { /* ... */ },
    _ => unreachable!(),
}
```

### Choosing between overloads

`call_value` resolves by arity and then by type, most specific first; a tie is `OpError::Ambiguous` rather than a silent choice. A generated facade should resolve once and then call through the key it got, so the static choice and the executed operator cannot disagree:

```rust
use rssn::kernel::{CallCtx, Value};

let session = rssn::Session::new();
let args = [Value::Float(0.5)];
let key = session.resolve_overload("sin", &args)?;   // OpKey
session.call_key(&key, &args, &CallCtx::new())?;     // exact dispatch
# Ok::<(), Box<dyn std::error::Error>>(())
```

`Session::overloads(name)` lists every signature with its key. An operator with no signature has no overloads and is reachable by name only; its key carries an all-zero `signature_hash`.

The match lattice is `Exact` > `Widened` (an `Int` into a `Real`, a `Real` into a `Complex`) > `Shaped` (same constructor, looser argument) > `Generic` (a type variable or `Dyn`), and a call is scored by its *worst* parameter.

## Host callbacks

The dynamic ABI supports serial, synchronous host callbacks. Register a `HostCallback` in a `CallCtx`, then pass its returned handle to `Session::call_ho`. The handles are appended after the ordinary arguments in their supplied order; they are ordinary function parameters in the operator's declared signature. For callback slots before or between ordinary arguments, put `Value::Function(handle)` at each position declared in the manifest and use `Session::call_value` or `Session::call_key` with the same context.

```rust
use std::sync::Arc;
use rssn::api::Session;
use rssn::kernel::{CallCtx, OpError, Value};
use rssn::kernel::plugin::NativeCallback;
use rssn::kernel::signature::{Signature, TypeExpr};

let session = Session::new();
let mut context = CallCtx::new();
let square = context.add_callback(Arc::new(NativeCallback::new(
    |args: &[Value]| {
        let x = args.first().and_then(Value::as_f64)
            .ok_or_else(|| OpError::Host("expected a floating-point input".into()))?;
        Ok(Value::Float(x * x))
    },
    Signature::new(vec![TypeExpr::Float], TypeExpr::Float),
)))?;
let result = session.call_ho(
    "num_integrate",
    &[
        Value::Float(0.0), Value::Float(1.0),
        Value::Float(1e-10), Value::Float(1e-10), Value::int(128),
    ],
    &[square], &context,
)?;
# Ok::<(), OpError>(())
```

The result is a record with `value`, `error`, `evaluations` and `converged` fields. `error` is the adaptive Gauss–Kronrod error estimate, not a rigorous enclosure. Exhausting the panel budget produces `converged = false`; equal endpoints return a zero integral without calling the host, and reversed bounds reverse the integral's sign. Callback errors propagate with their original error code and message, and the evaluator stops invoking the host after the first failure. The operator contracts for each callback-driven solver are in [NUMERICS.md](NUMERICS.md#callback-driven-solvers).

The callback bank snapshots and validates each signature once at registration. Signatures must be concrete, fixed-arity and unconstrained; structured tensor, record and variant values are recursively checked at invocation. A callback handle's type comes from this bank rather than a fabricated function type in `Value::type_expr()`. Inputs are checked before host code runs, and outputs are checked before returning them to the numerical kernel. The function type check uses argument contravariance, return covariance and exact argument count.

A callback may make a nested call into the same `Session`: RSSN releases the session graph borrow before dispatching a dynamic evaluator, and no bank lock or graph borrow is held while host signature or invocation code runs. A context must retain the registered callback object for as long as its handle is used. `NativeCallback` requires `Send + Sync`; RSSN does not make callbacks parallel implicitly, and operators needing callbacks advertise session-bound execution and host effects in the manifest. They have no symbolic rewrite or JIT/FFI/GPU implementation unless the descriptor explicitly provides one.

### Physical dimensions

`num_integrate` declares the polymorphic contract

```text
(a: Float[D], b: Float[D], abs_tol: Float[D*E], rel_tol: Float,
 max_panels: Int, f: (Float[D]) -> Float[E])
  -> {value: Float[D*E], error: Float[D*E], evaluations: Int, converged: Bool}
```

Supply concrete callback dimensions. The adapter converts quantities to coherent magnitudes before invoking the host and validates the callback's returned dimension. Bounds must have the same dimension, relative tolerance is dimensionless, and a nonzero absolute tolerance has the integral's dimension. An exactly zero absolute tolerance is dimension-polymorphic. Tolerances are nonnegative and cannot both be zero. Unknown dimensions never establish a concrete callback contract.

This boundary does not turn floating-point magnitudes into exact real values. A language bridge must preserve the floating representation, closure lifetime, thread restrictions and concrete type/dimension evidence of its own values. A bridge can create a fresh scoped callback handle for each kernel call; a persistent source-language callback object must remain distinct from RSSN's context-local raw handle.

### From C, and from the language bindings

A C host has no closure to hand over, so the C ABI registers a plain function pointer instead (`src/ffi/callback.rs`):

```c
typedef RssnStatus (*RssnCallbackFn)(void *user,
                                     const struct RssnSession *session,
                                     const uint32_t *args, size_t count,
                                     uint32_t *out);
```

`args` are `count` live cell ids holding the arguments; `out` must be set to a cell holding the result. Both are read and written with the ordinary `rssn_value_*` readers and constructors, so a callback needs no second API.

| Entry point | What it does |
|---|---|
| `rssn_callback_new(session, signature_json, fn, user, out)` | registers `fn` with an explicit `{"params": [...], "ret": ...}` signature |
| `rssn_callback_new_for(session, op, index, fn, user, out)` | copies the signature `op` declares at argument `index` |
| `rssn_callback_signatures(session, op, index, out_json)` | lists what `op` accepts there, for the few that declare more than one function type |
| `rssn_callback_free(session, cell)` | retires a registration into a reusable slot |

The registration lives in the session's callback bank, and `rssn_value_call` runs with a clone of that bank, so the cell holding the `Value::Function` is an ordinary argument. A declared signature that mentions a dimension variable is instantiated as dimensionless: a C callback sees plain numbers, which is what the engine passes it anyway. The four language bindings build on exactly this surface; `bindings/examples/` has one program per language.

### Manifest compatibility

The current manifest API version is 2. Operator metadata includes optional `rust_path` provenance, and callbacks appear as `HostCallback` evaluators. Binary consumers must negotiate the API version before decoding, because adding a field changes the binary struct layout. JSON readers can default the missing provenance field when reading older documents. Source provenance describes the adapter's origin; it does not promise that every backend or Rust signature is executable through the value ABI.

## Plugins

A plugin is a bundle of extensions registered through `Registry`:

```rust
use rssn::kernel::{Registry, SimplePlugin};

let mut session = rssn::Session::new();
let plugin = SimplePlugin::new("acme/twice", "0.1.0", |reg: &mut Registry<'_>| {
    reg.register_op(
        rssn::graph::OpDescriptor::new("acme_twice", rssn::graph::Arity::Fixed(1))
            .signature(rssn::kernel::Signature::scalars(1, rssn::kernel::TypeExpr::Real)),
    )?;
    reg.register_rewrites(
        rssn::graph::Tier::Normalize,
        &["acme/twice-zero: acme_twice(0) => 0"],
    )?;
    Ok(())
});
session.register(Box::new(plugin))?;
# Ok::<(), Box<dyn std::error::Error>>(())
```

Registration refuses an operator that declares neither a signature nor a `DynamicReason`: a plugin cannot make the manifest incomplete. It also refuses a name that clashes with an existing operator of a different shape; adding an overload of the same name requires `.overload()` on the descriptor.

`kernel::cdylib` defines a byte-level C ABI for loading a plugin from a shared library: one `bincode-next` buffer of `Vec<Value>` in, one of `Result<Value, String>` out. A `#[repr(C)]` mirror of `Value` would have to track every variant across two independently compiled artifacts and would break silently the day one is added; the deterministic encoding is already the stable description of a value. It sits behind the `plugin-cdylib` feature because a shared library runs arbitrary code in the host process. `Features::plugin_kinds` reports whether the build can load one, so a host that meets a `kind = "cdylib"` plugin in a build without the capability refuses it with a precise diagnostic. `tests/cdylib_plugin.rs` builds a plugin in C with `cc` and calls it end to end.

## Build capabilities

`KernelManifest.features` is what a host gates on before generating bindings:

| Field | Meaning |
|---|---|
| `dynamic_call`, `parallel_symbolic`, `higher_order` | the dynamic value ABI, the parallel symbolic phase, host callbacks |
| `jit`, `jit_branch`, `jit_index` | the optional JIT and what it lowers |
| `exact_units`, `affine_units`, `user_base_dimensions` | the exact unit layer |
| `structured_results` | `Solutions` / `OdeSolution` records cross the ABI |
| `sde` | the `sde` rule set ships, so its noise operators are callable |
| `plugin_abi`, `plugin_kinds` | the plugin ABI, and how a plugin may reach this build |

The `sde` flag covers the SDE rule set. `sde_wiener(seed, m, steps, h)` returns seeded Brownian increments of shape `steps × m` and dimension `sqrt(dim(h))`; `sde_levy_areas(seed, h, dw, terms)` returns conditioned iterated integrals with the step's dimension; `sde_scheme_info(name)` reports a named scheme's strong order, stochastic calculus, commutativity, adaptivity and Lévy-area requirements. Separate native SDE bindings expose owned drift and diffusion tapes, retained noise samples and actual integration methods. `num_analysis_sde_ensemble` executes an ensemble with a shared evaluation budget, and Rust drivers also accept native closures. For host callback values and their validation, see [host callbacks](#host-callbacks) and [numerical callbacks](NUMERICS.md#callback-driven-solvers).

## Which values can enter the graph

`KernelManifest.value_kinds` lists every `Value` variant with `in_term_graph: bool`. A variant with `in_term_graph = true` becomes a node of the expression graph and can be passed to any operator; one with `false` reaches only an operator with a dynamic evaluator, or comes back as a result.

`Int`, `Real`, `Float`, `Bool`, `String`, `Symbol`, `Unit`, `Quantity`, `Tensor`, `Term` and `Dyn` enter the graph. `Complex` enters only when its imaginary part is zero. `Sparse`, `Record`, `Variant`, `Function` and `Opaque` do not, and the manifest says why in each `note`.

Use `rssn_value_with_coherent_dimension` to attach a concrete dimension to an
existing Float or dense binary64 tensor whose values are already in coherent
units. For metres pass `{"base":"Length"}` as UTF-8 JSON with its byte length. The
result has its own value cell in the same session, and rank, empty extents and the
Float representation survive the attachment. Supply a dimensioned zero where an
operation requires a measured argument.

The JSON uses the same dimension schema as the manifest. Convert named units to
coherent values before attaching the dimension, and use `rssn_value_json` to
inspect the resulting wire dimension.

## Structured results

A result that is more than one number is a `Value::Record` with a declared `FlattenSchema`. That is deliberate: it crosses the dynamic ABI unchanged, it serialises with `bincode-next` for free, and the layout travels with the value.

| Type | Fields |
|---|---|
| `Solutions` | `variable`, `roots`, `multiplicities`, `conditions`, `complete` |
| `OdeSolutionView` | `t`, `y`, `flatten_order`, `events`, `nfev`, `rejected` |
| `SimResult` | `scenario`, `t`, `fields`, `schema` |

A proved absence is a closed `None` term. The value interface maps it to and from the `None` variant with no payload. For example, `primitive_root(8)` and `mode(list(1,2,3))` both reduce to `None`, while `primitive_root(n)` remains symbolic until the modulus is known. The numerical descriptive kernel resolves ties by choosing the smallest observation.

`Session::solve_structured` and `Session::solve_complex_structured` return `Solutions` over the real and complex domains respectively. Both expand symbolic lists into separate roots and reject unresolved solver calls. `OdeSolution::view` names an integrator's anonymous columns.

For closed complex coefficients outside the rational solver, `solve_complex` accepts polynomials up to degree 16. It checks that each coefficient is independent of the unknown before applying Aberth–Ehrlich. A transcendental equation such as `sin(x)-x=0` stays unresolved. A finite Taylor expansion cannot certify its root set.

An empty `multiplicities` means the solver did not distinguish them; it does not mean "all one" as a claim. `complete` is true only when the solver answered in its exhaustive `list(...)` form; a single root found on the way is reported with `complete = false`, because it is not a claim that the others do not exist.

`OdeSolutionView::dimensions` travels inside the record, so a host reading the `Value` does not have to go back to Rust for it.

## Dimensions and units

`rssn::dim` owns the only unit table in the crate. The dimension algebra, inference and diagnostics are described in [DIMENSIONS.md](DIMENSIONS.md); what a host reads from the manifest is:

* `UnitDef` — name, aliases, `DimExpr` dimension, exact `Scale` (`rat * pi^pi`), optional affine offset, prefixability, display, category.
* `UnitRegistry` — `list`, `lookup`, `resolve`, `register`, `format`, `snapshot`. `StandardRegistry` is the SI table; `register` adds to a process-wide overlay, and a name or alias that already belongs to a different unit is refused, so a plugin cannot silently redefine the metre.
* Everything is exact: the scale of a foot is the rational `381/1250`, of a degree `pi/180`, and the offset of `degC` is `27315/100`. A float would lose the distinction between `1 in` and `0.0254 m` after a few conversions.
* The table covers SI, the non-SI units accepted with it, the IAU astronomy units (`au`, `ly`, `pc`, `Rsun`, `Msun`, `Mearth`, `jup`), the CGS set (`dyn`, `erg`, `Gal`, `P`, `St`, `G`, `Oe`, `Mx`, `Ba`), and the common non-SI units of the Aevia design standard (`Da`/`u`, `kn`, `mph`, `acre`, and the dimensionless information units `bit`, `B`, `KiB`).
* `KernelManifest.units` carries `aliases`, `prefixable`, `category` and `since` as well as the name, dimension and scale, so a host can generate its unit table from the manifest alone.

`dim::constants` carries the CODATA 2022 constants with an exact rational value, a dimension and an SI unit, and distinguishes the ones that are **exact by definition** — the seven SI defining constants and everything derived from them — from the **measured** ones, which carry a standard uncertainty. `c` really is the integer `299792458`; `hbar` is `h/(2π)` exactly, carried as a rational times `π^-1`. `KernelManifest.constants` lists them, so a host can generate `Units.Constants` without a second table. Note that `G` is the gravitational constant here and the gauss in the unit table — different namespaces, on purpose.

A typed front end should declare dimensions with `Config::dimension_term`, which takes a `DimExpr` and never parses text:

```rust
use rssn::api::Config;
use rssn::kernel::DimExpr;

let config = Config::new().dimension_term("x", DimExpr::base("Currency"));
```

Unlike `Config::dimension(symbol, "Currency")` it cannot confuse a unit symbol with a base dimension, and a base the arena has never seen is defined on the way in.

`DimExpr` is the *type-level* mirror of a dimension: names instead of arena-local ids, so it can go in a manifest and be read back by another process. `DimExpr::to_term` interns unknown names on demand, which is how a host defines a base dimension (`Currency`) the engine has never seen.

## Threads and handles

A `Session` is single-threaded (its store sits behind a `RefCell`, so it is not `Sync`): use one session per thread. `Term<'s>` borrows a session and cannot outlive it; `TermRef` is `Copy + Send + Sync` and owns nothing — it is a `(session_id, node)` pair, and the originating session is required to resolve it. Rust calls to `Session::call` and `Session::compute` return `ComputeError::ForeignTerm` if they receive a term from another session; `compute_all` reports the error in that request's slot, and infallible Rust expression builders panic when their operands belong to different sessions.

`fork` gives a session its own graph, which can be moved to another thread; `merge` imports every node of another and translates dimension assumptions between the two arenas, failing on a disagreement rather than picking a winner. `Session::compute_all` is the supported way to compute several requests in parallel inside one session.

`Session::with_native_object_scope` lets a Rust host run a temporary action in the current session. The scope releases native objects created by the action on return or unwind. Earlier objects are still available, and local handles must stay inside the action.

## The C ABI

```c
#include "rssn.h"

int main(void) {
    char *json = rssn_manifest_json();
    if (!json) return 1;
    int ok = json[0] == '{' && rssn_manifest_hash() != 0;
    rssn_string_free(json);
    return ok ? 0 : 1;
}
```

Both the C ABI and the Rust API describe the same *standard* manifest snapshot, including the process-wide units visible at the first manifest call. The JSON encoding is reused and each call returns its own string. A host that installed plugins reads the richer per-session manifest through the Rust API. The rest of the C interface is summarised in [ARCHITECTURE.md](../ARCHITECTURE.md#c-interface).

## Adding an operator

For numerical functions supported by the composable codecs, add a Rust source path, ABI name, namespace and dimension policy to `codec-policy.tsv`, then run `bazel run //:refresh_contracts` and use the emitted overload through the same manifest and value-call APIs. [Binding generation and supported contract shapes](../tools/rssn-api-gen/README.md)

For operators registered directly, including symbolic rules and callback or native object adapters:

1. Register it with `Installer::op` or `Registry::register_op`.
2. Declare a `Signature` (`.signature(..)`), or a `DynamicReason` (`.dynamic_reason(..)`).
3. Add `.doc(..)`, `.category(..)` and `.since(..)` — the manifest is the documentation a host reads.
4. Run `bazel test //:contracts_test` and the operator tests.

Typed native object adapters derive the signature and arity from the same argument list. At runtime the adapter checks arity before decoding. Values are validated in depth-first order, with limits on depth, element count, and tensor shape before the native method runs. An operator that wants native compilation declares its lowering with `OpDescriptor::jit`; see [the JIT](BACKENDS.md#the-jit).
