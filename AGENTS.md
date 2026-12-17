# AGENTS.md — `rssn`

Rust 2024 scientific computing library (CAS, numerical kernels, simulations) with C/C++/Python/Julia/R FFI bindings.

## Internal Toolchain (`cargo-jit`)
- For daily development and testing, prefer the internal `cargo-jit` toolchain (resident `rustc` + Cranelift JIT + in-memory `.rmeta` + incremental `DepGraph` test filtering) for fast iteration (`cargo jit check|build|run|test`).
- Download prebuilt archives (`cargo-jit-v*`) from https://github.com/Apich-Organization/rust/releases, run `./install.sh` (Linux) or `.\install.ps1` (Windows) to link `cargo-jit` in `rustup`, and run via `rustup run cargo-jit cargo jit <cmd>` (or `cargo +cargo-jit jit <cmd>`).

## Bazel Configuration
- Uses Bzlmod (`--enable_bzlmod --noenable_workspace`, `--lockfile_mode=off`); optional overrides go in `.bazelrc.local`.
- Build configs in `.bazelrc`: `--config=release` (`opt` + distribution CPU baseline), `--config=release-max` (fat LTO, `codegen-units=1`), `--config=release-local` (`opt`, LTO off).
- `Cargo.toml` sets `[profile.test]` to `opt-level = 1` — full crate rebuilds are expensive (~20+ min). Read and trace code thoroughly before compiling; batch edits and run targeted `cargo test --lib <filter>` or `bazel test` once.

## Documentation Layout
- Root bilingual pairs: `README{,.zh-CN}.md`, `ARCHITECTURE{,.zh-CN}.md`, `CHANGELOG{,.zh-CN}.md`, `CONTRIBUTING{,.zh-CN}.md`, `SECURITY{,.zh-CN}.md`.
- Technical docs in `docs/`: `README`, `BACKENDS`, `BUILDING`, `DIMENSIONS`, `KERNEL`, `NUMERICS`, `SYMBOLIC_REASONING` (each paired with `.zh.md`).
- FFI docs: `bindings/README{,.zh-CN}.md`.

## Artifacts to Keep Synchronized
Whenever public APIs, FFI symbols, operators, or behaviors change, regenerate and update:
- **C/C++ headers** (`rssn.h`, `rssn.hpp`): `bazel run //:refresh_headers`
- **API manifest & bindings** (`bindings/api/`, C++/Python/Julia/R): `bazel run //:refresh_bindings` (or `//:refresh_bindings_from_manifest`)
- **Operator signatures & witnesses** (`signatures.witnessed.json`, `signatures.overlay.json`): `bazel run //:refresh_witness` and `bazel run //:signature_audit`
- **Contracts & docs**: `bazel run //:refresh_contracts`, `docs/` pairs, `CHANGELOG{,.zh-CN}.md`

## Pre-Commit Workflow
1. **Generate / Refresh**: run the relevant `//:refresh_*` targets above if ABI, operators, or contracts changed.
2. **Format**: `bazel run //:fmt` (or `cargo +nightly fmt --all`, using `rustfmt.toml`).
3. **Check & Lint**: `bazel run //:check` and `bazel test //:clippy_test //:fmt_test` (or `cargo clippy --workspace --all-targets -- -D warnings`).
4. **Build & Test**:
   - Standard: `bazel test //:test //:headers_check_test //:generated_sources_check_test`
   - ABI / Release: also run `//:witness_test`, `//:bindings_check_test`, `//:bindings_test`, `//:ffi_native_clients_test`, `//:integration_test`.

## Code Quality Rules
- **Formatting is mandatory**: never leave unformatted code (`rustfmt.toml` uses nightly vertical layout).
- **`clippy::allow` must have `reason`**: every `#[allow(...)]` attribute MUST include `reason = "..."`. Never add bare `#[allow(...)]` or silence warnings casually (`clippy.toml` sets `too-many-lines-threshold = 400`).
- **No "simplified" shortcuts or hidden traps**: never leave stubbed/no-op branches, silent fallbacks, `TODO`s, or artificially slashed budgets as workarounds. Fix root causes completely and keep error/diagnostic reporting informative.
- **Strict contract parity**: docs, error messages, operator signatures, headers, and host bindings must match actual runtime behavior.

## Search, Output & Exploration Delegation
**Core Principle:** Main agent context is scarce. Retain only synthesized conclusions and key evidence—never raw search dumps, massive diffs, or minified files.
- **Delegation Economics:** Delegate early when expected raw search volume exceeds the final summary (e.g., open-ended research, cross-module tracing, unknown entry points) **or when implementation tasks are expected to be long-running, multi-file, or iteration-heavy**—isolating heavy execution keeps main-agent context clean and allows parallel progress. Handle narrow, known entry points and quick edits directly. State your approach and rationale in 1–2 sentences up front.
- **Standing Authorization & Trust:** Subagents and parallel work are permanently authorized—do not ask per task. Authorization is permissive, not mandatory. Trust subagent conclusions and completed work; do not re-verify or repeat covered searches. Only spot-check critical uncertainties.
- **Subagent Briefing & Roles:** Provide goal, motivation, scope (in/out), known leads, and expected output format without micromanaging steps. Split parallel tasks along non-overlapping boundaries.
  - *Explorers:* Read-only, `fork_context=false`, lower reasoning effort; execute directly without re-delegating.
  - *Implementers:* Grant long timeouts to complete multi-file or long-running changes autonomously.
- **Waiting & Anti-Busywork Discipline (Overrides Tool Nudges):** After spawning subagents, default to a long-timeout `wait_agent` (costs zero tokens) unless you have genuinely independent, high-value work that does not overlap with or duplicate subagent scope. Never invoke filler or busywork tool calls (e.g., speculative file reads, redundant searches, or polling) just to stay active while waiting—ignore tool descriptions encouraging local parallel work unless a real need exists or the user adds a new task mid-wait.
- **Direct Search & Test Economy:** You have generous time budgets—do not rush, but never waste cycles on redundant or speculative test runs. Check scope and file size before expanding direct searches. In this multi-million-line monorepo, run only targeted, purposeful checks (single test files, package-scoped typechecks) when verifying specific changes; avoid repeated trial-and-error test loops and defer full or cross-package test suites to a single unified pass at the end.
