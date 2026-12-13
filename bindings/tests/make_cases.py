"""Validate the shared conformance table and sync its standalone Julia copy."""

from __future__ import annotations

import argparse
from pathlib import Path

SOURCE = Path(__file__).with_name("cases.tsv")
JULIA = SOURCE.parents[1] / "julia/test/cases.tsv"
HEADER = (
    "name", "kind", "payload", "target", "tolerance", "bindings",
    "expect_text", "expect_value", "expect_status",
)


def validate(data: bytes, *, recording: bool = False) -> int:
    lines = (line for line in data.decode("utf-8").splitlines()
             if line.strip() and not line.lstrip().startswith("#"))
    if next(lines, "").split("\t") != list(HEADER):
        raise ValueError("unexpected conformance table header")
    names = set()
    for line in lines:
        fields = line.split("\t")
        name = fields[0]
        if len(fields) != len(HEADER) or not name.strip() or name in names:
            raise ValueError(f"malformed or duplicate conformance case {name!r}")
        if not fields[1] or not fields[8] or (not recording and fields[8] == "ok" and not any(fields[6:8])):
            raise ValueError(f"missing operation or expectation for {name}")
        names.add(name)
    if not names:
        raise ValueError("empty conformance table")
    return len(names)


def sync(source: Path, destination: Path, *, check: bool) -> int:
    data = source.read_bytes()
    count = validate(data)
    if not destination.is_file() or destination.read_bytes() != data:
        if check:
            raise ValueError(f"{destination} is stale. Run python bindings/tests/make_cases.py")
        destination.write_bytes(data)
    return count


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="fail on drift without writing")
    args = parser.parse_args()
    print(f"{sync(SOURCE, JULIA, check=args.check)} shared conformance cases")
