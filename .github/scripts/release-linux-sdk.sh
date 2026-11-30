#!/usr/bin/env bash
set -euo pipefail
target=${1:?pass a Rust target triple}
dist_name=${2:?pass the distribution name}
case "$target" in
  x86_64-*) arch=amd64 ;;
  aarch64-*) arch=arm64 ;;
  riscv64gc-*) arch=riscv64 ;;
  *) exit 1 ;;
esac
case "$target" in
  *-musl) image=alpine:3.23 ;;
  *-gnu) image=debian:trixie-slim ;;
  *) exit 1 ;;
esac
bash .github/scripts/verify-target.sh "$target"
cargo rustc --locked --target "$target" --profile ffi --all-features --lib --crate-type staticlib,cdylib
mkdir -p dist
docker run --rm --platform "linux/$arch" \
  --volume "$PWD:/src:ro" \
  --volume "$CARGO_TARGET_DIR/$target/ffi:/libraries:ro" \
  --volume "$PWD/dist:/dist" \
  --workdir /src --env "OUTPUT_UID=$(id -u)" --env "OUTPUT_GID=$(id -g)" \
  "$image" sh -euxc '
    if command -v apk >/dev/null; then
      apk add --no-cache build-base cmake git python3 py3-pip py3-setuptools py3-wheel R-dev
      py=python3
    else
      apt-get update
      apt-get install -y --no-install-recommends build-essential cmake git python3-venv r-base-core r-base-dev
      python3 -m venv /tmp/sdk-python
      /tmp/sdk-python/bin/python -m pip install "setuptools>=77" wheel
      py=/tmp/sdk-python/bin/python
    fi
    git config --global --add safe.directory /src
    "$py" .github/scripts/package-sdk.py "$1" "$2" /libraries /dist
    chown -R "$OUTPUT_UID:$OUTPUT_GID" /dist
  ' sh "$target" "$dist_name"
