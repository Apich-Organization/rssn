#!/usr/bin/env bash
# A child process must work too, since several test suites spawn target binaries.
set -euo pipefail
target=${1:?pass a Rust target triple}
work=$(mktemp -d "$RUNNER_TEMP/rust-target.XXXXXX")
trap 'rm -rf "$work"' EXIT
cat > "$work/main.rs" <<'RS'
fn main() {
    if std::env::args().len() == 1 {
        let status = std::process::Command::new(std::env::current_exe().unwrap())
            .arg("child").status().unwrap();
        assert!(status.success());
    }
}
RS
key=${target//-/_}
linker="CARGO_TARGET_${key^^}_LINKER"
flags=()
if [[ -n "${!linker:-}" ]]; then flags+=("-Clinker=${!linker}"); fi
suffix=""
if [[ "$RUNNER_OS" == Windows ]]; then
  flags+=(-Clinker=rust-lld)
  suffix=".exe"
fi
read -r -a target_flags <<< "${RUSTFLAGS:-}"
rustc --target "$target" "${flags[@]}" "${target_flags[@]}" "$work/main.rs" -o "$work/smoke$suffix"
"$work/smoke$suffix"
