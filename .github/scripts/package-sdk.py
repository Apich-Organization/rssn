#!/usr/bin/env python3
"""Package and test prebuilt RSSN libraries inside the target userspace."""

import argparse
import json
import os
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "bazel"))

from runner import Build
from rssn_tasks import package_ffi


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target")
    parser.add_argument("dist_name")
    parser.add_argument("libraries", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()

    # Packaging consumes the checkout and the already-built target libraries.
    # The native container supplies the C/C++ compiler and Python for validation.
    with tempfile.TemporaryDirectory(prefix="rssn-package-config-") as temp:
        config = Path(temp) / "host.json"
        config.write_text(json.dumps({
            "workspace": str(ROOT),
            "env": {},
            "rust": {"version": f"host: {args.target}"},
            "windows": os.name == "nt",
            "python": sys.executable,
        }))
        build = Build({
            "config": str(config),
            "project": "rssn",
            "target": args.target,
            "workflow": "package-ffi-from-binaries",
            "scope": "sdk",
            "sources": {"rssn/Cargo.toml": str(ROOT / "Cargo.toml")},
            "extra": [],
            "plugin": "",
            "lto": "thin",
            "build": ["validate"],
        }, Path)
        build.root = ROOT
        package_ffi(build, [
            "--dist-name", args.dist_name, "--dist-dir", str(args.output),
            "--native-dir", str(args.libraries), "--headers-dir", str(ROOT),
        ], from_binaries=True)


if __name__ == "__main__":
    main()
