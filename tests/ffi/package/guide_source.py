"""Compile the C embedding guide and its documented callback declaration together."""

from pathlib import Path
import re
import sys


output, *guides = map(Path, sys.argv[1:])
source = ['#include "rssn.h"\n']
for guide in guides:
    text = guide.read_text(encoding="utf-8")
    blocks = list(re.finditer(r"^```c\n(.*?)^```[ \t]*$", text, re.M | re.S))
    if not blocks:
        raise SystemExit(f"{guide}: missing C example")
    for block in blocks:
        line = text.count("\n", 0, block.start()) + 2
        source.extend([f'#line {line} "{guide.name}"\n', block[1]])
output.write_text("".join(source), encoding="utf-8")
