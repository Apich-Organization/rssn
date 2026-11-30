#!/usr/bin/env python3
"""Extract release notes for a given version from CHANGELOG.md."""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path
from urllib.parse import unquote, urljoin, urlsplit

HEADING_RE = re.compile(r"^##\s+\[?v?([^\s\]]+)\]?(?:\s|$)")
LINK_DEF_RE = re.compile(r"^\[[^\]]+\]:\s+\S+")
INLINE_LINK_RE = re.compile(r"(?<=\]\()[^()\s]+(?=\))")


def extract_section(changelog_text: str, version: str) -> str | None:
    target = version.lstrip("v")
    lines = changelog_text.splitlines()
    headings = [
        index
        for index, line in enumerate(lines)
        if (match := HEADING_RE.match(line)) and match[1].lower() == target.lower()
    ]
    if not headings:
        return None
    if len(headings) > 1:
        raise ValueError(f"duplicate release heading for {version}")
    collected = []
    for line in lines[headings[0] + 1:]:
        if HEADING_RE.match(line) or LINK_DEF_RE.match(line):
            break
        collected.append(line)
    return "\n".join(collected).strip() or None


def resolve_source_links(notes: str, directory: Path, source_url: str) -> str:
    root = directory.resolve()

    def resolve(match: re.Match[str]) -> str:
        target = match[0]
        parsed = urlsplit(target)
        if parsed.scheme or target.startswith(("/", "#")):
            return target
        path = (root / unquote(parsed.path)).resolve()
        if not path.is_relative_to(root) or not path.exists():
            raise ValueError(f"invalid repository link in release notes: {target}")
        return urljoin(f"{source_url.rstrip('/')}/", target)

    return INLINE_LINK_RE.sub(resolve, notes)


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Extract release notes for a version from CHANGELOG.md."
    )
    parser.add_argument(
        "--version",
        required=True,
        help="Target version (with or without leading 'v').",
    )
    parser.add_argument(
        "--changelog",
        default="CHANGELOG.md",
        help="Path to CHANGELOG.md (default: CHANGELOG.md).",
    )
    parser.add_argument(
        "--output",
        default="",
        help="Optional output file path; prints to stdout if omitted.",
    )
    parser.add_argument("--required", action="store_true", help="Fail when the release has no notes.")
    parser.add_argument("--source-url", help="Verify and expand relative inline links using this source tree URL.")
    args = parser.parse_args()

    version = args.version.lstrip("v")
    changelog_path = Path(args.changelog)
    notes: str | None = None

    try:
        if changelog_path.is_file():
            text = changelog_path.read_text(encoding="utf-8")
            notes = extract_section(text, version)
        if notes and args.source_url:
            notes = resolve_source_links(notes, changelog_path.parent, args.source_url)
    except ValueError as error:
        parser.error(f"{changelog_path}: {error}")

    if not notes and args.required:
        parser.error(f"{changelog_path}: no release notes for {version}")
    if not notes:
        notes = f"Release v{version}."

    output_text = f"{notes.rstrip()}\n"
    if args.output:
        Path(args.output).write_text(output_text, encoding="utf-8")
    else:
        sys.stdout.write(output_text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
