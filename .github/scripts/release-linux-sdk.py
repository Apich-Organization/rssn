#!/usr/bin/env python3
"""Verify and package an RSSN Linux SDK in its target container."""

import argparse
import os
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
ARCHES = {"x86_64": "amd64", "aarch64": "arm64", "riscv64gc": "riscv64"}
IMAGES = {"gnu": "debian:trixie-slim", "musl": "alpine:3.23"}
BOOTSTRAP = """\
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
if [ -n "${OUTPUT_UID:-}" ]; then
  chown -R "$OUTPUT_UID:$OUTPUT_GID" /dist
fi
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=[f"{arch}-unknown-linux-{abi}" for arch in ARCHES for abi in IMAGES])
    parser.add_argument("dist_name")
    parser.add_argument("--libraries", type=Path, help="use prebuilt libraries instead of invoking Cargo")
    parser.add_argument("--output", type=Path, default=ROOT / "dist")
    parser.add_argument("--engine", choices=("docker", "podman"), default="docker")
    args = parser.parse_args()
    if args.libraries is None:
        if sys.platform == "linux":
            subprocess.run([sys.executable, ROOT / ".github/scripts/verify-target.py", args.target], check=True)
        cargo_target = Path(os.environ.get("CARGO_TARGET_DIR", ROOT / "target")).resolve()
        subprocess.run(["cargo", "rustc", "--locked", "--target", args.target, "--profile", "ffi",
                        "--all-features", "--lib", "--crate-type", "staticlib,cdylib"],
                       env=os.environ | {"CARGO_TARGET_DIR": str(cargo_target)}, cwd=ROOT, check=True)
        libraries = cargo_target / args.target / "ffi"
    else:
        libraries = args.libraries.resolve()
    for name in ("librssn.so", "librssn.a"):
        if not (libraries / name).is_file():
            parser.error(f"missing SDK library {libraries / name}")
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    arch, _, _, abi = args.target.split("-")
    ownership = []
    if sys.platform == "linux":
        ownership = ["--env", f"OUTPUT_UID={os.getuid()}", "--env", f"OUTPUT_GID={os.getgid()}"]
    subprocess.run([
        args.engine, "run", "--rm", "--platform", f"linux/{ARCHES[arch]}",
        "--volume", f"{ROOT}:/src:ro", "--volume", f"{libraries}:/libraries:ro",
        "--volume", f"{output}:/dist", "--workdir", "/src", *ownership, IMAGES[abi],
        "sh", "-euxc", BOOTSTRAP, "sh", args.target, args.dist_name,
    ], check=True)


if __name__ == "__main__":
    main()
