# Which assumptions travel with a rewrite?

[Manuscript](main.tex) · [Bibliography](references.bib) · [Finite calculations](check.py)

The paper follows a simplification from a local assumption to a value that can be used outside its scope. It then asks which checks must be repeated on the emitted register program.

## Build and check

From this directory, run the following with XeLaTeX, BibTeX and Python 3.10 or later.

```sh
make
python3 check.py
```

The build produces `main.pdf`. The equivalent build scripts are `sh build.sh` and `.\build.ps1`. The calculation uses only the Python standard library. Bazel runs it in `//:rustdoc_test` and the CI documentation target `//:docs_test`. The PDF build stays separate. Expected output follows.

```text
65025 ordered pairs, 0 frontier mismatches, 96 local-cost misses
label masses [4, 5], forward 5, reverse 5
```

Each bit in a three-bit mask represents a distinct requirement. The enumeration compares **all** unions with unions after subset pruning, then tests a separate policy that keeps only locally cheapest alternatives. It checks the algebra in the paper. It does not invoke the Rust search or measure its speed.

The second calculation sums rational first moments. The Rust mixture also contains a zero-mass label. The paper omits it from the two positive fibres and discusses the null-marginal case separately.

## Reproduce the regression cases

Use adjacent checkouts of [RSSN at 607dc31c](https://github.com/Apich-Organization/rssn/tree/607dc31c4a554af1b3803e146e2faedea7d2facd) and [Aevia at 0b0a124b](https://github.com/Apich-Organization/aevia/tree/0b0a124b79b62d01d8222a0f36051ee887a8475f) to match the code discussed in the paper. The manuscript and the Python calculation are in this later documentation revision. Run from the RSSN root with default features and the locked dependencies. The first build can be large.

```sh
cargo test --locked -p rssn --lib -- graph::proof_trace:: graph::window::tests:: graph::facts::tests::
cargo test --locked -p rssn --test deduction --test lir_domains --test joint_disintegration --test joint_measure_source
cargo test --locked -p rssn --test risch_tower -- integration_decisions_export_handles_and_replay_obstructions --exact
(cd ../aevia && cargo test --locked -p aevia-core --test assumptions --test call_contracts --test unit_systems)
```

| Question | Implementation | What to inspect |
| --- | --- | --- |
| Can a later proof justify an earlier congruence? | [Replay](../src/graph/proof_trace.rs) and [candidate projection](../src/graph/proof_trace/projection.rs) | The two tests beginning with `overlapping_premises` and `congruence_optimises` cover shared requirements and the time cutoff. |
| Which condition reaches the caller? | [Premise tracking](../src/deduction/support.rs), [Aevia guard projection](https://github.com/Apich-Organization/aevia/blob/0b0a124b79b62d01d8222a0f36051ee887a8475f/crates/aevia-core/src/assumptions.rs) | [Scoped extraction](../tests/deduction.rs) retains the source condition and its selected conjunct. The [opening program](https://github.com/Apich-Organization/aevia/blob/0b0a124b79b62d01d8222a0f36051ee887a8475f/crates/aevia-core/tests/assumptions.rs) runs in both evaluators. |
| Can a comparison survive a write or a loop? | [Float classes](../src/deduction/machine.rs) and [LIR replay](../src/backend/lir_domains.rs) | [Machine checks](../tests/lir_domains.rs) change the value, endpoint or recursive base case. |
| Does the evidence match the request? | [Mixed fibres](../tests/joint_disintegration.rs), [source reversal](../tests/joint_measure_source.rs) and [integration](../tests/risch_tower.rs) | Change the mass of an atom or substitute a different integrand. Reusing the old evidence must fail. |
| Which numerical information is admissible? | [Signs](../src/graph/facts.rs), [symbolic powers](../src/graph/dim_expr.rs) and [static unit systems](https://github.com/Apich-Organization/aevia/blob/0b0a124b79b62d01d8222a0f36051ee887a8475f/crates/aevia-dim/src/systems.rs) | Compare a numerical estimate with an enclosure and distinguish formal exponents from pointwise evaluation. |
