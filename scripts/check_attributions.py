#!/usr/bin/env python3
"""Regenerate or verify checked-in third-party license notices."""

from __future__ import annotations

import argparse
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]
WORKSPACES = (ROOT,)
VERSION = "cargo-about 0.9.3"


def generate(workspace: Path) -> str:
    with tempfile.TemporaryDirectory() as tmpdir:
        output = Path(tmpdir) / "ATTRIBUTIONS.md"
        subprocess.run(
            [
                "cargo", "about", "generate", "--frozen",
                "--config", str(workspace / "about.toml"),
                str(ROOT / "about.hbs"), "-o", str(output),
            ],
            cwd=workspace,
            check=True,
        )
        generated = output.read_text(encoding="utf-8")
    if not generated.strip():
        raise ValueError(f"cargo-about produced empty output for {workspace}")
    return generated


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace stale notices")
    args = parser.parse_args()
    try:
        version = subprocess.check_output(["cargo", "about", "--version"], text=True).strip()
        if version != VERSION:
            raise ValueError(f"expected {VERSION}, found {version}")
        # Finish every generator before publishing any changes.
        notices = {root / "ATTRIBUTIONS.md": generate(root) for root in WORKSPACES}
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}", file=sys.stderr)
        print("Install cargo-about@0.9.3 and run cargo fetch --locked in each workspace.", file=sys.stderr)
        return 1

    stale = False
    for target, generated in notices.items():
        path = target.relative_to(ROOT)
        if target.is_file() and target.read_text(encoding="utf-8") == generated:
            print(f"OK: {path} is up to date.")
        elif args.write:
            target.write_text(generated, encoding="utf-8", newline="\n")
            print(f"Updated {path}")
        else:
            print(f"ERROR: {path} is missing or stale.", file=sys.stderr)
            stale = True
    if stale:
        print("Run bazel run //:refresh_attributions to regenerate.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
