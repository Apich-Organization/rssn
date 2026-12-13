#!/usr/bin/env python3
"""Check that the published RSSN guides have linked English and Chinese editions."""

from pathlib import Path
import re
from urllib.parse import unquote


# Mathematical coefficient notation such as [x^k](a/b) is common in these
# guides. Restrict checks to inline links to files, outside fenced examples.
FILE_LINK = re.compile(r"\]\(([^()\s?#]+\.\w+)(?:[?#][^()\s]*)?\)")


def prose_lines(page: Path):
    """Yield numbered Markdown lines outside backtick and tilde fences."""
    closing = None
    for line, text in enumerate(page.read_text(encoding="utf-8").splitlines(), 1):
        if closing is not None:
            if closing.fullmatch(text.strip()):
                closing = None
            continue
        if start := re.match(r"^\s*(`{3,}|~{3,})", text):
            fence = start[1]
            closing = re.compile(re.escape(fence[0]) + "{" + str(len(fence)) + ",}")
            continue
        yield line, text
    if closing is not None:
        raise ValueError(f"{page}: unclosed Markdown fence")


def local_files(text: str):
    for target in FILE_LINK.findall(text):
        if not target.startswith(("/", "https:", "http:", "mailto:")):
            yield unquote(target)


def verify_links(page: Path, base: Path) -> None:
    for line, text in prose_lines(page):
        for target in local_files(text):
            if not (base / target).is_file():
                raise SystemExit(f"{page}:{line}: missing linked file {target}")


def verify_pairs(docs: Path) -> int:
    english = {path.name.removesuffix(".md"): path for path in docs.glob("*.md")
               if not path.name.endswith(".zh.md")}
    chinese = {path.name.removesuffix(".zh.md"): path for path in docs.glob("*.zh.md")}
    if not english or english.keys() != chinese.keys():
        raise SystemExit(f"unpaired RSSN guides: {sorted(english.keys() ^ chinese.keys())}")
    for name, original in sorted(english.items()):
        translation = chinese[name]
        for page, sibling in [(original, translation), (translation, original)]:
            content = page.read_text(encoding="utf-8")
            title = content.partition("\n")[0]
            if not title.startswith("# ") or f"]({sibling.name})" not in content:
                raise SystemExit(f"{page.name}: missing title or link to {sibling.name}")
            if page == translation and not re.search(r"[\u3400-\u9fff]", title):
                raise SystemExit(f"{translation.name}: missing Chinese title")
    return len(english)


def main() -> None:
    root = Path(__file__).resolve().parent.parent
    pairs = verify_pairs(root / "docs")
    patterns = (
        "*.md", "docs/*.md", "examples/*.md", "bindings/*.md", "bindings/*/*.md",
        "tests/fixtures/*.md", "tools/*/README*.md", "preprint/README.md",
        "scripts/ffi-package/README*.md",
    )
    pages = sorted(page for pattern in patterns for page in root.glob(pattern))
    for page in pages:
        # The SDK README templates are installed at the root of each archive.
        verify_links(page, root if page.parent == root / "scripts/ffi-package" else page.parent)
    print(f"checked {pairs} paired RSSN documentation editions and file links on {len(pages)} pages")


if __name__ == "__main__":
    main()
