# Contributing to RSSN

[简体中文](CONTRIBUTING.zh-CN.md)

## Set up and run a focused test

Use Rust 1.100 or newer, Python 3.11 or newer, and Bazelisk to select the Bazel version in `.bazelversion`. Run commands from the repository root. For example, this runs the integration tests for shape-preserving interpolation:

```console
cargo test --locked -p rssn --test interp_shape_preserving
```

For a change to a numerical algorithm, include a reference value, residual, conservation law or limiting case that would detect the failure. For a performance change, report the input size, build profile, backend and before/after timings on the same machine.

## Find the implementation and its checks

| Change | Sources | Relevant CI checks |
|---|---|---|
| Rewrites, assumptions, units | `src/rules`, `src/graph`, `src/dim` | `bazel test //:rust_all_features_test //:contracts_test` |
| Numerical methods, simulation, execution | `src/kernels`, `src/sim`, `src/backend` | `bazel test //:rust_all_features_test`. For device changes, run `bazel test //:gpu_test` on a wgpu adapter. |
| Host operators and generated contracts | `src/kernel`, `tools/rssn-api-gen` | `bazel test //:api_generator_test //:contracts_test` |
| C ABI and language bindings | `src/ffi`, `bindings` | `bazel test //:headers_check_test //:ffi_native_clients_test //:bindings_check_test //:bindings_test` |
| Guides and runnable examples | `docs`, `examples` | `bazel test //:docs_test` |

Keep published operator names and keys stable. For a generated numerical operator, register its Rust path and dimensional policy in `tools/rssn-api-gen/codec-policy.tsv`. For a directly registered operator, supply its dimension rule, signature or dynamic typing reason, and manifest documentation. After a C ABI change, regenerate the headers with `bazel run //:refresh_headers`. [Operator generation](tools/rssn-api-gen/README.md) · [Host contract](docs/KERNEL.md)

Run `bazel test //:fmt_test //:clippy_test` for Rust changes. The build guide lists the formatting toolchain, language runtimes, and smaller test batches for machines with limited disk space. [Build guide](docs/BUILDING.md) · [Architecture](ARCHITECTURE.md)

## Submit the change

Keep the pull request focused. Include the problem, the relevant behavior before and after the change, and the test command you ran. For confidential reports, use the [security policy](SECURITY.md).

To submit a signed commit with a Developer Certificate of Origin (DCO) sign-off, review the certificate, configure your Git identity and signing key, and run `git commit -s -S` after staging your change. Lowercase `-s` adds your `Signed-off-by` trailer. Uppercase `-S` signs the commit with your configured key. Inspect both with `git log -1 --show-signature --format=full`. [DCO 1.1](https://developercertificate.org/) · [Git commit options](https://git-scm.com/docs/git-commit)
