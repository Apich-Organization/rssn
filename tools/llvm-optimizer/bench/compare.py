"""Measure prebuilt LLVM research benchmarks."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.dont_write_bytecode = True
from affinity import pin_cpu
from run import measure


def compare_io(study, baseline_name, groups, rounds):
    study = study.resolve(strict=True)
    suffix = ".exe" if os.name == "nt" else ""
    baseline = study / f"{baseline_name}{suffix}"
    if not baseline.is_file():
        raise ValueError(f"missing baseline executable {baseline}")
    variants = [
        entry for entry in sorted(study.iterdir())
        if entry.is_file() and entry != baseline and
        (entry.suffix.lower() == ".exe" if suffix else os.access(entry, os.X_OK))
    ]
    if not variants:
        raise ValueError(f"no other benchmark executables in {study}")
    results = {}
    with TemporaryDirectory(prefix="rssn-zstd-io-") as directory:
        for name, generate in (("parquet", "generate"), ("hdf5", "generate-hdf5")):
            fixture = Path(directory) / name
            subprocess.run([baseline, generate, fixture], check=True)
            results[name] = {
                entry.stem: measure(baseline, entry, [name, fixture, rounds], groups)
                for entry in variants
            }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cpu", type=int, help="pin to one CPU on a host with process affinity support")
    modes = parser.add_subparsers(dest="mode", required=True)

    pair = modes.add_parser("pair", help="measure and compare two compatible executables")
    pair.add_argument("baseline", type=Path)
    pair.add_argument("experiment", type=Path)
    pair.add_argument("--pairs", type=int, default=11)
    pair.add_argument("--runner", help="run both executables through a program such as Wine")
    pair.add_argument("--output", type=Path, help="also write the JSON result to this file")

    zstd = modes.add_parser("zstd-io", help="compare I/O executables in a study directory")
    zstd.add_argument("study", type=Path)
    zstd.add_argument("--groups", type=int, default=21)
    zstd.add_argument("--rounds", type=int, default=10)
    zstd.add_argument("--baseline", default="base", help="baseline executable stem")

    execute = modes.add_parser("run", help="run a harness that already measures its variants")
    execute.add_argument("binary", type=Path)
    execute.add_argument("--runner", help="run the executable through a program such as Wine")
    execute.add_argument("--env", action="append", default=[], metavar="NAME=VALUE")

    args = sys.argv[1:]
    separator = args.index("--") if "--" in args else len(args)
    options = parser.parse_args(args[:separator])
    workload = args[separator + 1:]
    if options.cpu is not None:
        try:
            pin_cpu(options.cpu)
        except (OSError, ValueError) as error:
            parser.error(f"--cpu: {error}")
    if options.mode == "pair":
        if options.pairs < 3:
            parser.error("--pairs must be at least 3")
        result = measure(options.baseline.resolve(strict=True), options.experiment.resolve(strict=True),
                         workload, options.pairs, [options.runner] if options.runner else ())
        report = json.dumps(result)
        if options.output is not None:
            options.output.write_text(report + "\n", encoding="utf-8")
        print(report)
    elif options.mode == "zstd-io":
        if workload or options.groups < 3 or options.rounds < 1:
            parser.error("zstd-io needs at least 3 groups and a positive number of rounds")
        try:
            print(json.dumps(compare_io(options.study, options.baseline, options.groups, options.rounds)))
        except (OSError, ValueError, subprocess.CalledProcessError) as error:
            parser.error(f"zstd-io: {error}")
    else:
        path = options.binary.resolve(strict=True)
        runner = [options.runner] if options.runner else []
        env = os.environ.copy()
        for entry in options.env:
            name, equals, value = entry.partition("=")
            if not name or not equals:
                parser.error("--env expects NAME=VALUE")
            env[name] = value
        subprocess.run([*runner, path, *workload], env=env, check=True)


if __name__ == "__main__":
    main()
