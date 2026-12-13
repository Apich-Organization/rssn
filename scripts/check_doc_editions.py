#!/usr/bin/env python3
"""Check that the published RSSN guides have linked English and Chinese editions."""

from pathlib import Path
import re
from urllib.parse import unquote


# Mathematical coefficient notation such as [x^k](a/b) is common in these
# guides. Restrict checks to inline links to files, outside fenced examples.
FILE_LINK = re.compile(r"\]\(([^()\s?#]+\.\w+)(?:[?#][^()\s]*)?\)")


def verify_links(page: Path, base: Path) -> None:
    fence = ""
    for line, text in enumerate(page.read_text(encoding="utf-8").splitlines(), 1):
        if fence:
            if text.lstrip().startswith(fence):
                fence = ""
        elif start := re.match(r"^\s*(`{3,}|~{3,})", text):
            fence = start[1]
        else:
            for target in FILE_LINK.findall(text):
                if target.startswith(("/", "https:", "http:", "mailto:")):
                    continue
                if not (base / unquote(target)).is_file():
                    raise SystemExit(f"{page}:{line}: missing linked file {target}")
    if fence:
        raise SystemExit(f"{page}: unclosed Markdown fence")


def main() -> None:
    docs = Path(__file__).resolve().parent.parent / "docs"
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
    root = docs.parent
    patterns = (
        "*.md", "docs/*.md", "examples/*.md", "bindings/*.md", "bindings/*/*.md",
        "tests/fixtures/*.md", "tools/*/README*.md", "preprint/README.md",
        "scripts/ffi-package/README*.md",
    )
    pages = sorted(page for pattern in patterns for page in root.glob(pattern))
    for page in pages:
        # The SDK README templates are installed at the root of each archive.
        verify_links(page, root if page.parent == root / "scripts/ffi-package" else page.parent)
    print(f"checked {len(english)} paired RSSN documentation editions and file links on {len(pages)} pages")


if __name__ == "__main__":
    main()
