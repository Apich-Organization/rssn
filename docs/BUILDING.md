# Building, testing and releasing RSSN

[中文](BUILDING.zh.md)

Bazel is the reference build: it produces the Rust library, the C artifacts, the
generated headers and the release archives, and it runs the test, binding and
generator workflows. Cargo remains usable for development. Both read the same
`Cargo.lock`.

## Toolchain

Use Bazel 7.7.1 through Bazelisk, Python 3.11 or later, and the Rust toolchain
specified by `Cargo.toml`. If Bazelisk is installed as `bazelisk` without a
`bazel` alias, substitute `bazelisk` in every command below. On Windows, put
Bazel's output root on an NTFS volume, for example
`bazelisk --output_user_root=D:/bz build //:headers`.

Header and binding regeneration, and their checks, use clang-format 23.1.5. Set
`CLANG_FORMAT` or pass `--repo_env=CLANG_FORMAT=/path/to/clang-format` when it is
outside `PATH`. The RSSN module also exports its source, workflow rules and LLVM
pass for Aevia.

## Browser builds with Cargo

For a single-threaded browser application targeting `wasm32-unknown-unknown`,
disable the default features and select the JavaScript randomness backend in
the application manifest. This example assumes a sibling RSSN checkout.

```toml
[dependencies]
rssn = { path = "../rssn", default-features = false }

[target.'cfg(all(target_arch = "wasm32", target_os = "unknown"))'.dependencies]
getrandom = { version = "0.4", features = ["wasm_js"] }
```

With the target installed, run `cargo build --target wasm32-unknown-unknown`
from the application. The Zstandard dependency needs a Wasm-capable C compiler
and archiver such as Clang and llvm-ar. Use wasm-bindgen for the browser glue.

RSSN enables faer’s Rayon backend only on non-Wasm targets. On Wasm, the
optimized dense matrix product runs sequentially. Cargo unifies features,
so another dependency enabling `faer/rayon` can still pull in `atomic-wait`.
The symbolic scheduler and time budgets use the browser's monotonic clock
through `web-time`. The host must expose `performance.now()`. This configuration
does not cover the JIT, GPU or native plugins.

## Targets

| Command | Output or check |
|---|---|
| `bazel build //:rustlib` | Development Rust library used by downstream crates |
| `bazel run //:check` | Workspace type checking without linking test binaries |
| `bazel build //:manifest` | Kernel manifest JSON under `bazel-bin/manifest/` |
| `bazel build //:headers` | C and C++ headers under `bazel-bin/headers/` |
| `bazel build //:ffi_distribution` | Static and shared C libraries, one rustc invocation |
| `bazel build //:ffi_dev` | All-feature development cdylib for binding work |
| `bazel run //:example -- quickstart` | A Rust example, with an optional `--profile` |

| Test target | Coverage |
|---|---|
| `//:test` | Default Rust suite and generated contracts |
| `//:rust_minimal_test` | Rust tests with default features disabled |
| `//:rust_all_features_test` | Full-feature Rust tests, including runnable GPU tests |
| `//:integration_test` | Features, contracts, headers, witness replay and all four bindings |
| `//:rust_ignored_test //:witness_test` | Long numerical regressions and replay of the checked-in signatures |
| `//:clippy_test` / `//:fmt_test` | Strict Clippy, and nightly rustfmt |
| `//:rustdoc_test` | Check bilingual guides, local file links and the preprint calculation. Build all-feature Rust API docs with strict link diagnostics. |
| `//:docs_test` | Run the same checks, Rust examples and the `rssn` crate doctests |
| `//:abelian_certificates_test` | Abelian reduction tests, certificates verified with SymPy 1.14 |
| `//:ffi_native_clients_test` | Native C and C++ clients: static linkage on Linux, shared elsewhere |
| `//:bindings_check_test //:bindings_test` | Generated bindings and the Python, Julia, R and C++ suites |
| `//:generated_sources_check_test` | Generated contracts, structured rules, bindings and codecs |
| `//:api_generator_test` | Source model and generator, without linking RSSN |
| `//:headers_check_test` | Generated C and C++ headers |

CI runs the default, minimal and all-feature suites with
`--test_arg=--batches=4` to limit simultaneous test binaries on disk. On a
machine with little space, `--define=rssn_bounded_tests=1` runs
`//:rust_all_features_test` two integration binaries at a time and reclaims each
executable. The Abelian certificate test needs
`--repo_env=PYTHON=/absolute/path/to/python` to select its SymPy environment.

The binding integration test needs Python with NumPy, Julia, R with development
headers, and CMake with a C++ compiler. It installs the R package into the build
state and passes the same explicit library file to every suite. Add
`--config=release` to exercise the optimized cdylib. Where R uses a separate C++
toolchain, select a compatible compiler with `--repo_env=CXX=/path/to/c++`.

| Regeneration target | Effect |
|---|---|
| `bazel run //:refresh_headers` | Rewrite `rssn.h` and `rssn.hpp` without compiling libRSSN |
| `bazel run //:refresh_contracts` | Refresh native contracts, bindings and codecs |
| `bazel run //:refresh_bindings` | Refresh the language facades with a fresh manifest |
| `bazel run //:refresh_bindings_from_manifest -- --manifest manifest.json` | Refresh facades from an already linked build |
| `bazel run //:refresh_witness` | Collect a fresh test trace and mine `signatures.witnessed.json` |

## Third-party license notices

After changing dependencies, `Cargo.lock`, `about.toml` or `about.hbs`, regenerate
`ATTRIBUTIONS.md` from the repository root and review the diff.

```sh
cargo install --locked cargo-about@0.9.3
cargo fetch --locked
bazel run //:refresh_attributions
bazel test //:attributions_check_test
```

CI runs this check separately from `//:test`. It uses `cargo about generate --frozen`
in temporary storage and fails if the checked-in notice is missing or stale.

## Rust and C artifacts

`bazel build //:rustlib` builds the `rlib` used by downstream crates.
`cargo check` emits Rust metadata for type checking. Build the C static and
shared libraries explicitly when preparing C artifacts:

```sh
bazel run //:refresh_headers
bazel build //:ffi_distribution
cc -I. examples/c/smoke.c bazel-bin/ffi_distribution/ffi/librssn.a -lm -lpthread -ldl -o smoke
./smoke
```

The default FFI distribution includes the Cranelift JIT, NumPy `.npy` I/O and
wgpu. It uses a generic target CPU and unwind semantics so guarded C entries can
return `RssnStatus::Panic`. FFT planning can still select CPU instructions at
runtime. C linker flags vary by platform.

Direct Cargo builds use the Rust target baseline so cross-builds never inherit
the build machine's CPU. For a local-only benchmark, set `RUSTFLAGS="-C target-cpu=native"`.
The normal build script uses only the Rust standard library. Header generation
requires the optional `dev-headers` feature as well as `DEV=1`, which keeps
cbindgen and its dependencies out of ordinary Rust builds. Setting `DEV=1`
without that feature reports an error, so stale headers cannot be mistaken for a
successful regeneration.

## Required build inputs

Two version-controlled tables are build inputs, not generated artifacts of the
library:

* `signatures.overlay.json` declares stronger contracts than a rule set states.
  It is copied into the build output unchanged. Git checkouts, source archives
  and Cargo packages must include it.
* `signatures.witnessed.json` holds the signatures mined from the test corpus
  (see [the embedding kernel](KERNEL.md#witnessed-signatures)). Regenerate it
  with `bazel run //:refresh_witness`.

A missing file fails the build with a message naming it, so two builds of the
same sources cannot produce different manifests. Invalid signatures fail
manifest construction instead of silently changing the typed API. Local
signature edits are source changes and belong in the same commit as the code
that uses them. Operators without a witness keep their declared, derived or
overlay signatures.

Build metadata honours `SOURCE_DATE_EPOCH`, `VERGEN_IDEMPOTENT` and explicit
`VERGEN_*` overrides. On Linux it reads host details from `/etc/os-release`,
`/proc` and `uname`; platforms or source archives without those facilities, or
without Git, report `unknown`. The CPU count uses Rust's available parallelism
and may reflect a container quota. For reproducible metadata, set
`VERGEN_IDEMPOTENT=1` with `SOURCE_DATE_EPOCH` and supply explicit `VERGEN_*`
values.

## Release builds

`bazel run //:package_ffi` or `bash scripts/build_ffi.sh --package` writes the
archive; on Windows use `scripts/build_ffi.ps1 -Package`. The archive holds the
libraries, generated headers, examples and bilingual guides, with a companion
SHA-256 file. For development,
`bazel run //:package_ffi_dev -- --dist-dir dist` packages
`//:ffi_distribution_dev` and names the archive with a `-dev` suffix.

The release uses all features, fat LTO and the LLVM optimizer, so configure the
host's matching LLVM SDK first. `bazel run --config=release-max //:release_ffi`
packages the native SDK and the four language bindings, then runs the packaged
client tests before publishing; the `--llvm-overlay` and `-LlvmOverlay` wrapper
flags retain the `-llvm` archive suffix. `//:release_pass_gate` runs the LLVM
probe before building the two libraries. `//:package_ffi_from_binaries` accepts
`--native-dir` and `--headers-dir` for an existing matching set of artifacts and
runs the same validation. `bazel run //:ffi_package_smoke -- --archive
/path/to/rssn.tar.gz` checks an existing archive.

`--config=release` uses ThinLTO with 16 codegen units; `--config=release-local`
disables LTO and keeps O3 with the optimizer enabled; `--config=release-max`
uses fat LTO and one codegen unit. `--define=rssn_lto` and
`--define=rssn_codegen_units` override either setting for controlled
experiments. These configurations apply to linked artifacts and are separate
from the legacy Cargo release profile. Compare numerical parity and runtime of
the workload before choosing a different distribution profile.

### LLVM optimizer

The LLVM pass requires CMake, a C++ compiler and the host LLVM SDK matching the
full version in `rustc -vV`. Bazel looks for the corresponding
`llvm-config-<major>` or accepts an explicit path. On a Windows build host, set
`--repo_env=RSSN_LLVM_IMPORT_LIBRARY=/path/to/host-llvm.lib` to the import
library exporting the LLVM C++ API of the process that loads the plugin. CMake
selects the host module format and link options. Where the stock rustc lacks the
LLVM exports the plugin uses, set `--repo_env=RUSTC=/absolute/path/to/rustc` to
a compatible compiler and optionally `CARGO` to its Cargo executable.

```sh
bazel test --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:llvm_optimizer_test //:release_pass_test
bazel build --config=release --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:rustlib
bazel build --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:ffi //:ffi_static
bazel run --config=release-max --repo_env=RSSN_LLVM_CONFIG=/path/to/llvm-config //:release_ffi -- --dist-dir dist
```

`//:ffi` builds the dynamic library and its import library where applicable, and
`//:ffi_static` the static archive. `//:package_ffi_portable` builds without the
plugin. The host plugin is a Rust action input passed to target rustc with
`-Zllvm-plugins`; the standalone library uses its O3 pipeline with LTO off so
the pass runs during the library build. The optimizer enables portable power,
endpoint-guard and unit-log transforms; the Linux x86-64 build also uses the
spill-pressure transform, and the Windows x64 MSVC target the Win64-compatible
libm passes. Individual passes decide whether a target and function are
eligible.

For Windows MSVC, Linux GNU or musl, macOS and FreeBSD targets,
`--define=rssn_llvm_standalone=1` runs the plugin on post-LTO bitcode in the
SDK's `opt`. Bazel replaces the final codegen object with the output of `llc` and
passes the original Cargo linker arguments back to rustc; the ELF and Mach-O
routes emit position-independent objects for shared libraries and static
archives. Pass the same define to `//:release_pass_test` to check the platform's
shared and static libraries, any import library, and Cargo's dependency
tracking.

```sh
bazel test --config=release-max --define=rust_target=x86_64-pc-windows-msvc --define=rssn_llvm_standalone=1 //:release_pass_test
bazel run --config=release-max --define=rust_target=x86_64-pc-windows-msvc --define=rssn_llvm_standalone=1 //:release_ffi -- --dist-dir dist
```

CI runs nightly, stable, and the workspace MSRV on Linux x86-64, Arm64, and
RISC-V 64 with glibc and musl, Windows x86-64 and Arm64 with MSVC, and macOS
Intel and Apple Silicon. The release workflow packages the C/C++ SDK and the
Python, Julia, and R bindings for these ten targets. It uses the portable
release build for Linux musl and RISC-V, and runs RISC-V binaries under QEMU.
The musl wheels use musllinux tags.

Release CI takes SDK and compiler paths from the JSON maps
`RSSN_RELEASE_LLVM_CONFIGS`, `RSSN_RELEASE_LLVM_IMPORT_LIBRARIES`,
`RSSN_RELEASE_RUSTCS` and `RSSN_RELEASE_CARGOS`, keyed by Rust target triple, and
enables `--repo_env=RSSN_FETCH_LLVM_SDK=1` on Unix. With LLVM 23.1.5, Bazel can
fetch a checksum-pinned SDK on Linux x86-64, Linux Arm64 and macOS Arm64. Intel
macOS and Windows use the portable build when an optimized SDK is unavailable.
`RSSN_RELEASE_RUNNERS` selects prepared runners for optimized builds. An explicit `RSSN_LLVM_CONFIG` takes precedence over
the download. CI also accepts the shared `RSSN_RUSTC` and `RSSN_CARGO` paths.

### Cross-compilation

Set `--define=rust_target=<triple>` and install that Rust target plus its native
linker, C toolchain and SDK. The optional plugin runs on the build host. A JSON
file selected by `--repo_env=RSSN_TARGET_ENV=/absolute/path/to/toolchains.json`
maps Rust triples to toolchain environment variables; Bazel reads it as a
configuration input.

```json
{
  "aarch64-unknown-linux-gnu": {
    "CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_LINKER": "/usr/bin/aarch64-linux-gnu-gcc",
    "CARGO_TARGET_AARCH64_UNKNOWN_LINUX_GNU_RUNNER": "/usr/bin/qemu-aarch64 -L /usr/aarch64-linux-gnu",
    "CC_aarch64_unknown_linux_gnu": "/usr/bin/aarch64-linux-gnu-gcc",
    "AR_aarch64_unknown_linux_gnu": "/usr/bin/aarch64-linux-gnu-ar"
  }
}
```

```sh
bazel build --config=release-max --define=rust_target=aarch64-unknown-linux-gnu \
  --repo_env=RSSN_TARGET_ENV=/absolute/path/to/toolchains.json //:ffi_distribution
```

Choose the corresponding Cargo `_LINKER` and `_RUNNER` keys for other triples.
The target toolchain can supply its own C and C++ compiler, archiver, sysroot,
`PKG_CONFIG_*`, Windows `INCLUDE` and `LIB`, or macOS `SDKROOT`. A linker is
sufficient for the cross-build probe; Rust tests can execute through a
configured runner. Native development targets do not need the LLVM SDK.

## Cache and timing

Bazel tracks the declared first-party sources, Cargo manifests and locks, and
the LLVM plugin independently. Rust actions use Cargo to schedule compiler
invocations in a stable local source mirror, and unchanged files keep their
modification times, so an action invalidated by a source edit reuses Cargo
fingerprints, third-party compilation and rustc's development CGU cache.
Deleted inputs are removed from the mirror, and toolchain configuration is part
of the local state key. The release plugin path in rustflags includes a digest
of the library and its optimization settings. Distribution builds use generic
CPU flags and deterministic RSSN metadata.

The local build state defaults to `.bazel-cache/`; on Windows use a short
absolute path, for example `--repo_env=BAZEL_SCI_CACHE=C:/b/r`. A separate
`--disk_cache` retains Bazel action outputs, and
`--repo_env=RSSN_SCCACHE=/path/to/sccache` reuses an existing compiler cache.
After replacing toolchain binaries or an SDK in place, run
`bazel sync --configure` before measuring. Local actions depend on host
toolchains and are never scheduled on remote executors.

Compare release settings on the same machine, toolchain, input and target. Keep
distinct cache directories for cold measurements and reuse the cache with the
exact invocation for warm ones. `--define=rssn_timings=1` saves the Cargo timing
report in the printed target directory, and `--profile=/path/to/profile.gz`
measures the actions and Bazel overhead. `--define=rssn_jobs=N` sets the nested
Cargo and CMake job limit independently of Bazel's scheduling limit. To compare
the crate's parallel frontend, add `--define=rssn_frontend_threads=4`; the
wrapper applies `-Zthreads` only to RSSN and keeps that experiment in a separate
Cargo cache.

## Benchmarks

Run a timing workload with `bazel run //:benchmark -- NAME`.

| Name | Workload |
|---|---|
| `backends` | Batch execution through the reference interpreter, tape and JIT |
| `engine-timing` | End-to-end symbolic requests with the `tools` profile |
| `extract` | Expression extraction and reachable-class traversal |
| `eval-cost` | Cold and cached evaluation cost |
| `cp-als` | Rank-three tensor decomposition and sweep cost |
| `groebner-elimination` | Block elimination and lexicographic Gröbner bases |
| `fft-plans` | Forward transforms at composite and power-of-two sizes |
| `parallel-kernels` | One-worker and parallel execution across numerical kernels |
| `parallel-sim` | One-worker and parallel execution across simulation kernels |

The timing examples use the `tools` profile by default; test-backed reports use
the `test` profile with one test executing at a time. Set `RAYON_NUM_THREADS` to
choose the worker count for the parallel side, for example
`RAYON_NUM_THREADS=4 bazel run //:benchmark -- parallel-kernels`.

`bazel run //:benchmark_ci -- --help` runs the Criterion smoke suite or collects
every timing report. Linux CI exercises Criterion in test mode; set the
`benchmark_reports` input when dispatching CI to collect Criterion results and
all nine timing workloads. Enable `llvm_benchmarks` to run the paired callback,
lane, ABI, RustFFT, zstd decoding, doubleFast and FSE workloads; Bazel then
installs the pinned Linux LLVM SDK unless `RSSN_LLVM_CONFIG` is set, builds the
libm counting probes, validates the paired outputs and uploads timing JSON.

To compare one benchmark across two checkouts, share an absolute
`CRITERION_HOME`, keep the same toolchain and machine, and save a baseline on the
earlier revision:

```sh
bazel run //:benchmark -- engine -- economy_qr --save-baseline before
bazel run //:benchmark -- engine -- economy_qr --baseline before
```

Use the same source, target directory, feature flags, toolchain and worker count
for both revisions. The `polynomials` group measures both Lagrange input layouts
and compares scalar Horner evaluation with the batch kernel on the same points;
`fixed_prefix_scan` compares one-block scans with fixed 256-element blocks;
`numerical_codec_dispatch` measures repeated value calls on a constructed
session; `mesh_triangle_areas` runs the same cells at one and four workers,
excluding pool setup; `special_combinatorics` covers balanced and unbalanced log
coefficients, binomial overflow and multinomial partitions; `beta_quantiles`
covers an interior probability, an upper-tail probability and an analytic
tiny-tail case; `finite_field_ntt` measures cold generator setup, cached lookup
and convolutions at two sizes with warm plans, clearing the process-local reuse
pool before each timed iteration; `kalman_history` measures forward filtering
and smoothed means at three observation counts.

## Distribution channels

The reusable CI workflow verifies the generated language bindings against an
all-features Linux build and runs Python, Julia, R and C++ against that same
shared library. The release workflow requires that CI result, including for
nightly builds.

Push a version tag matching `Cargo.toml` to start the versioned release
workflow: it tests the tagged commit and uploads the checksummed C archives to a
draft. Publishing the draft locks its tag and assets and creates a GitHub release
attestation. Check the package version and SHA-256 file against the archive
before linking, and verify a download with
`gh release verify-asset TAG ARCHIVE --repo Apich-Organization/rssn`.

Daily builds from the default branch use UTC tags `nightly-YYYY-MM-DD`, each an
immutable GitHub prerelease. The crates.io job applies only to versioned
publications and requires environment approval. The **Release** workflow's
`dry_run` option validates and builds without publishing.
