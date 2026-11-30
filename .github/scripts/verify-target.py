#!/usr/bin/env python3
"""Compile a small Rust program and prove that it and its child can run."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory


SOURCE = """\
fn main() {
    if std::env::args().len() == 1 {
        let status = std::process::Command::new(std::env::current_exe().unwrap())
            .arg("child").status().unwrap();
        assert!(status.success());
    }
}
"""


def verify(target, runner=()):
    key = target.replace("-", "_").upper()
    linker = os.environ.get(f"CARGO_TARGET_{key}_LINKER")
    if not linker and target.endswith("-windows-msvc"):
        linker = "rust-lld"
    encoded = os.environ.get("CARGO_ENCODED_RUSTFLAGS")
    flags = encoded.split("\x1f") if encoded else os.environ.get("RUSTFLAGS", "").split()
    if linker:
        flags.append(f"-Clinker={linker}")
    rustc = shutil.which("rustc") or "rustc"
    windows_target = "-windows-" in target
    with TemporaryDirectory(prefix="rust-target-", dir=os.environ.get("RUNNER_TEMP")) as directory:
        root = Path(directory)
        source = root / "main.rs"
        source.write_text(SOURCE, encoding="utf-8")
        binary = root / ("smoke.exe" if windows_target else "smoke")
        subprocess.run([rustc, "--target", target, *flags, source, "-o", binary], check=True)
        subprocess.run([*runner, binary], check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", help="Rust target triple")
    parser.add_argument("--runner", action="append", default=[], help="runner command or one runner argument")
    args = parser.parse_args()
    verify(args.target, args.runner)


if __name__ == "__main__":
    main()
