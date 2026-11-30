#!/usr/bin/env python3
"""Run every example the READMEs show, so the documentation cannot drift.

    python bindings/tests/run_readme_examples.py            # every language
    python bindings/tests/run_readme_examples.py python     # one of them

The READMEs are the front door of each binding, and an example that does not run
is worse than no example. This script extracts the fenced code blocks of a
README, evaluates them in order in one shared namespace (so a block may use what
an earlier one defined), and reports the blocks that fail.

A block that is *meant* to raise -- the strict-dimension conflict, a callback
that throws -- wraps the call in the language's own error handling, which is
what the README shows anyway.

For C++, compile complete programs on their own and combine the fragments of
each guide in reading order, using the same CMake target as other clients.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
BINDINGS = HERE.parent
ROOT = BINDINGS.parent

FENCE = re.compile(r"^```([A-Za-z+]*)\s*$")

#: The runner template for each language: a list of blocks, each evaluated at
#: top level so that state carries over and an error stays inside its block.
RUNNERS = {
    "python": """\
import sys, traceback
sys.path.insert(0, {python_path!r})   # the checkout's package, as the README assumes
blocks = {blocks!r}
failures = 0
for index, block in enumerate(blocks, 1):
    print(f"BLOCK {{index}}", flush=True)
    try:
        exec(compile(block, f"<block {{index}}>", "exec"), globals())
    except Exception as error:
        failures += 1
        print(f"FAIL {{index}}: {{type(error).__name__}}: {{error}}", flush=True)
print(f"{{len(blocks) - failures}}/{{len(blocks)}} blocks ran")
sys.exit(1 if failures else 0)
""",
    "julia": """\
push!(LOAD_PATH, {julia_path})        # the checkout's package, as the README assumes
blocks = {blocks}
failures = 0
for (index, block) in enumerate(blocks)
    println("BLOCK ", index)
    flush(stdout)
    try
        Base.include_string(Main, block)
    catch error
        global failures += 1
        println("FAIL ", index, ": ", sprint(showerror, error))
    end
end
println(length(blocks) - failures, "/", length(blocks), " blocks ran")
exit(failures == 0 ? 0 : 1)
""",
    "r": """\
grDevices::pdf(NULL)   # a plot in an example goes nowhere when this runs unattended
blocks <- {blocks}
failures <- 0L
for (index in seq_along(blocks)) {{
    cat("BLOCK", index, "\\n")
    flush(stdout())
    tryCatch({{
        eval(parse(text = blocks[[index]]), globalenv())
    }}, error = function(condition) {{
        failures <<- failures + 1L
        cat("FAIL", index, ":", conditionMessage(condition), "\\n")
    }})
}}
cat(length(blocks) - failures, "/", length(blocks), " blocks ran\\n")
quit(status = if (failures == 0L) 0L else 1L)
""",
}

LANGUAGES = {
    "python": {"command": [sys.executable, "-u"], "suffix": ".py"},
    "julia": {"command": ["julia"], "suffix": ".jl"},
    "r": {"command": ["Rscript"], "suffix": ".R"},
}


def read_blocks(path: Path, fence: str) -> list[str]:
    """The fenced blocks of `fence` in `path`, in order."""
    blocks: list[str] = []
    current: list[str] | None = None
    for line in path.read_text(encoding="utf-8").splitlines():
        match = FENCE.match(line)
        if match:
            if current is None:
                current = [] if match.group(1) == fence else None
                if match.group(1) == fence:
                    continue
            else:
                blocks.append("\n".join(current).strip("\n"))
                current = None
            continue
        if current is not None:
            current.append(line)
    if current:
        raise SystemExit(f"{path}: unterminated code fence")
    # A block that documents an installation step, or that shows a shape rather
    # than a program, says so with `# not run` on its first line.
    return [block for block in blocks
            if block.strip() and "# not run" not in block.splitlines()[0]]


def runner_for(language: str, blocks: list[str]) -> str:
    template = RUNNERS[language]
    if language == "python":
        return template.format(blocks=blocks, python_path=str(BINDINGS / "python"))
    if language == "julia":
        return template.format(
            blocks="[\n" + ",\n".join(_julia_string(block) for block in blocks) + "\n]",
            julia_path=json.dumps(str(BINDINGS / "julia" / "src")))
    return template.format(blocks="c(\n" + ",\n".join(_r_string(b) for b in blocks) + "\n)")


def _julia_string(text: str) -> str:
    """Encode code as a literal Julia string without interpolating its contents."""
    return json.dumps(text, ensure_ascii=False).replace("$", "\\$")


def _r_string(text: str) -> str:
    """An R string literal for a whole block: `"` is escaped, `\\` is not."""
    return '"' + text.replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n") + '"'


def guides(language: str):
    if language == "python":
        for filename in ("KERNEL.md", "KERNEL.zh.md"):
            guide = ROOT / "docs" / filename
            yield guide, read_blocks(guide, language)
    for directory, stem in [(BINDINGS / language, "README"), (BINDINGS, "README"),
                            (BINDINGS / "api", "CONTRACT")]:
        for suffix in [".md", ".zh-CN.md"]:
            readme = directory / (stem + suffix)
            blocks = read_blocks(readme, language)
            if blocks:
                yield readme, blocks
            elif directory == BINDINGS / language:
                raise SystemExit(f"{readme}: no {language} examples")


def run_language(language: str, verbose: bool) -> int:
    spec = LANGUAGES[language]
    if shutil.which(spec["command"][0]) is None:
        raise SystemExit(f"{language}: {spec['command'][0]} not on PATH")
    failed_guides = sum(run_guide(language, readme, blocks, verbose) for readme, blocks in guides(language))
    return int(failed_guides != 0)


def run_guide(language: str, readme: Path, blocks: list[str], verbose: bool) -> int:
    spec = LANGUAGES[language]
    with tempfile.TemporaryDirectory() as directory:
        script = Path(directory) / f"readme{spec['suffix']}"
        script.write_text(runner_for(language, blocks), encoding="utf-8")
        completed = subprocess.run(spec["command"] + [str(script)], capture_output=True,
                                   text=True, cwd=ROOT)
    output = completed.stdout + completed.stderr
    failures = [line for line in output.splitlines() if line.startswith("FAIL ")]
    summary = [line for line in output.splitlines() if "blocks ran" in line]
    print(f"== {language}: {readme.relative_to(ROOT)}")
    print(f"   {summary[0] if summary else 'no summary'}")
    for line in failures:
        print(f"   {line}")
    failed = bool(failures or completed.returncode or not summary)
    if verbose or failed:
        for line in output.splitlines():
            if not line.startswith("BLOCK "):
                print(f"     | {line}")
    return int(failed)


def cpp_programs(blocks: list[str]):
    """Standalone programs and the guide's sequence of function-body fragments."""
    includes, body = [], []
    for block in blocks:
        if re.search(r"^int main\s*\(", block, re.MULTILINE):
            yield block
        else:
            for line in block.splitlines():
                (includes if line.startswith("#include ") else body).append(line)
    if body:
        yield "\n".join([*includes, "int main() {", *body, "}"])


def run_cpp(verbose: bool) -> int:
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory)
        build = source / "build"
        cmake = ["cmake_minimum_required(VERSION 3.16)", "project(readme LANGUAGES CXX)",
                 "set(CMAKE_CXX_STANDARD 17)", "enable_testing()",
                 f'add_subdirectory("{(BINDINGS / "cpp").as_posix()}" client EXCLUDE_FROM_ALL)']
        targets = []
        for readme, blocks in guides("cpp"):
            for index, program in enumerate(cpp_programs(blocks), 1):
                target = f"readme_{len(targets)}"
                targets.append(target)
                (source / f"{target}.cpp").write_text(program, encoding="utf-8")
                label = f"{readme.relative_to(ROOT).as_posix()}/{index}"
                cmake.extend([f"add_executable({target} {target}.cpp)",
                              f"target_link_libraries({target} PRIVATE rssn_client)",
                              f"add_test(NAME {label} COMMAND {target})"])
        (source / "CMakeLists.txt").write_text("\n".join(cmake), encoding="utf-8")
        env = os.environ.copy()
        if os.name == "nt" and env.get("RSSN_LIB"):
            library = Path(env["RSSN_LIB"])
            dll_dir = library if library.is_dir() else library.parent
            env["PATH"] = str(dll_dir) + os.pathsep + env.get("PATH", "")
        for command in [
            ["cmake", "-S", source, "-B", build],
            ["cmake", "--build", build, "--config", "Release", "--target", *targets],
            ["ctest", "--test-dir", build, "-C", "Release", "-R", "^bindings/", "--output-on-failure"],
        ]:
            step = subprocess.run(command, env=env, capture_output=True, text=True)
            if verbose or step.returncode:
                print(step.stdout, step.stderr)
            if step.returncode:
                return 1
        print(f"C++: {len(targets)} README programs passed")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("languages", nargs="*", metavar="LANGUAGE")
    parser.add_argument("--verbose", action="store_true")
    args = parser.parse_args(argv)
    wanted = args.languages or ["all"]
    for language in wanted:
        if language not in {*LANGUAGES, "cpp", "all"}:
            parser.error(f"unknown binding language: {language}")
    if "all" in wanted:
        wanted = sorted(LANGUAGES) + ["cpp"]

    failures = 0
    for language in wanted:
        if language == "cpp":
            failures += run_cpp(args.verbose)
        else:
            failures += run_language(language, args.verbose)
    print("every README example ran" if failures == 0 else f"{failures} language(s) failed")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
