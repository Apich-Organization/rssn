#!/usr/bin/env python3
"""Run a locked Cargo workspace in bounded batches on the selected target."""

import argparse
import itertools
import json
from pathlib import Path
import shlex
import shutil
import subprocess


def cargo(args, **kwargs):
    command = [shutil.which("cargo") or "cargo", *args]
    print("+", shlex.join(command), flush=True)
    return subprocess.run(command, **kwargs)


def batches(items, size=8):
    items = iter(items)
    while group := list(itertools.islice(items, size)):
        yield group


def test_batch(flags, selection, target_dir, harness=()):
    # Match the Bazel test runner's bounded storage. Only remove executables
    # reported for this batch, including Cargo's hard links to those binaries.
    with subprocess.Popen(
        [shutil.which("cargo") or "cargo", "test", *flags, "--no-fail-fast",
         "--message-format=json-render-diagnostics", *selection, *harness],
        stdout=subprocess.PIPE, text=True, encoding="utf-8", errors="replace",
    ) as process:
        print("+", shlex.join(["cargo", "test", *flags, *selection, *harness]), flush=True)
        executables = {}
        for line in process.stdout:
            if not line.startswith('{"reason":'):
                print(line, end="", flush=True)
                continue
            entry = json.loads(line)
            if entry["reason"] == "compiler-message":
                print(entry["message"]["rendered"] or "", end="", flush=True)
            if entry["reason"] == "compiler-artifact" and entry["profile"]["test"] and entry["executable"]:
                executables[entry["executable"]] = entry["filenames"]
        status = process.wait()
    for executable, files in executables.items():
        artifact = Path(executable).resolve()
        if not artifact.is_relative_to(target_dir) or not artifact.exists():
            continue
        for filename in files:
            link = Path(filename).resolve()
            if link != artifact and link.is_relative_to(target_dir) and link.exists() and link.samefile(artifact):
                link.unlink()
        artifact.unlink()
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target")
    parser.add_argument("features", choices=("minimal", "default", "all"))
    parser.add_argument("--include-ignored", action="store_true")
    parser.add_argument("--compile-example", action="append", default=[], metavar="NAME")
    args = parser.parse_args()

    features = {"minimal": ["--no-default-features"], "default": [], "all": ["--all-features"]}[args.features]
    metadata = json.loads(cargo(
        ["metadata", "--locked", "--format-version=1", "--filter-platform", args.target, *features],
        check=True, stdout=subprocess.PIPE, encoding="utf-8",
    ).stdout)
    flags = ["--locked", "--target", args.target, *features]
    target_dir = Path(metadata["target_directory"]).resolve()
    members = set(metadata["workspace_members"])
    enabled = {node["id"]: set(node["features"]) for node in metadata["resolve"]["nodes"]}
    harness = ["--", "--include-ignored"] if args.include_ignored else []
    failures = []
    packages = [package for package in metadata["packages"] if package["id"] in members]
    targets = [(package, target) for package in packages for target in package["targets"]
               if enabled[package["id"]].issuperset(target.get("required-features", []))]
    for kind in ("test", "example", "bench"):
        names = sorted({target["name"] for _, target in targets
                        if target["kind"] == [kind] and (kind == "bench" or target["test"])})
        for group in batches(names):
            selection = [arg for name in group for arg in (f"--{kind}", name)]
            if test_batch([*flags, "--workspace"], selection, target_dir, () if kind == "bench" else harness):
                failures.append(f"{kind}: {', '.join(group)}")

    if test_batch([*flags, "--workspace"], ["--lib", "--bins"], target_dir, harness):
        failures.append("unit tests")

    for command, switches in (
        ("test", ["--doc", "--no-fail-fast", *harness]),
        ("doc", ["--no-deps"]),
        ("build", ["--profile", "test", "--bins"]),
    ):
        if cargo([command, *flags, "--workspace", *switches]).returncode:
            failures.append(f"{command} {' '.join(switches)}")

    for package, example in targets:
        if example["kind"] != ["example"]:
            continue
        name = example["name"]
        runnable = example["crate_types"] == ["bin"] and name not in args.compile_example
        command = "run" if runnable else "build"
        if cargo([command, *flags, "--profile", "test", "-p", package["name"], "--example", name]).returncode:
            failures.append(f"example {package['name']}/{name}")

    if failures:
        raise SystemExit("Failed checks:\n  " + "\n  ".join(failures))


if __name__ == "__main__":
    main()
