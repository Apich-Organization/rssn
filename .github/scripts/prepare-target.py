#!/usr/bin/env python3
"""Prepare a Rust target on its host, including Linux emulation and musl."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import tarfile
import tempfile


OCI_ARCH = {"x86_64": "amd64", "aarch64": "arm64", "riscv64gc": "riscv64"}
LINUX = {f"{arch}-unknown-linux-{libc}" for arch in OCI_ARCH for libc in ("gnu", "musl")}
DARWIN = {f"{arch}-apple-darwin" for arch in ("x86_64", "aarch64")}
WINDOWS = {f"{arch}-pc-windows-msvc" for arch in ("x86_64", "aarch64")}
ZIG_VERSION = "0.15.2"
ZIG_SHA256 = {
    "x86_64": "02aa270f183da276e5b5920b1dac44a63f1a49e55050ebde3aecc9eb82f93239",
    "aarch64": "958ed7d1e00d0ea76590d27666efbf7a932281b3d7ba0c6b01b0ff26498f667f",
}
HOST_TOOLS = {"HOST_CC": "gcc", "HOST_CXX": "g++", "HOST_AR": "ar"}


def run(*args, **kwargs):
    return subprocess.run(args, check=True, **kwargs)


def install_linux_packages(arch, libc, signing_fixtures):
    if not shutil.which("apt-get"):
        raise ValueError("Use a Debian or Ubuntu Linux environment for automatic toolchain installation.")
    packages = ["build-essential", "cmake", "ninja-build", "fontconfig", "libfontconfig1-dev"]
    if signing_fixtures:
        packages += ["gnupg", "openssh-client"]
    if arch == "riscv64gc":
        packages += ["qemu-user-static", "binfmt-support"]
        if libc == "gnu":
            packages += ["gcc-riscv64-linux-gnu", "g++-riscv64-linux-gnu"]
    elif libc == "gnu":
        packages += ["libvulkan1", "mesa-vulkan-drivers"]
    run("sudo", "apt-get", "update")
    run("sudo", "apt-get", "install", "-y", *packages)
    if arch == "riscv64gc":
        run("sudo", "update-binfmts", "--enable", "qemu-riscv64")
        binfmt = Path("/proc/sys/fs/binfmt_misc/qemu-riscv64")
        if not binfmt.is_file() or "enabled" not in binfmt.read_text().splitlines():
            raise ValueError("The Linux kernel did not enable the QEMU RISC-V binary handler.")


def zig_compiler(work, arch):
    host = platform.machine()
    if host not in ZIG_SHA256:
        raise ValueError(f"No pinned Zig build for Linux host {host}.")
    stem = f"zig-{host}-linux-{ZIG_VERSION}"
    archive = work / f"{stem}.tar.xz"
    run("curl", "--fail", "--location", "--retry", "3", "-o", archive,
        f"https://ziglang.org/download/{ZIG_VERSION}/{archive.name}")
    with archive.open("rb") as stream:
        if hashlib.file_digest(stream, "sha256").hexdigest() != ZIG_SHA256[host]:
            raise ValueError(f"Zig checksum mismatch for {archive.name}.")
    with tarfile.open(archive, "r:xz") as package:
        package.extractall(work, filter="data")
    bin_dir = work / "bin"
    bin_dir.mkdir()
    zig = work / stem / "zig"
    zig_target = f'{arch.removesuffix("gc")}-linux-musl'
    for tool in ("cc", "c++", "ar"):
        wrapper = bin_dir / tool
        if tool == "ar":
            source = f"os.execv({str(zig)!r}, [{str(zig)!r}, 'ar', *sys.argv[1:]])\n"
        else:
            source = f"""\
# cc-rs and CMake can supply LLVM triples, and rustc passes GCC's Cortex-A53 erratum flag.
args = []
remaining = iter(sys.argv[1:])
for arg in remaining:
    if arg in ("--target", "-target"):
        next(remaining)
    elif arg.startswith("-Wl,"):
        flags = [f for f in arg[4:].split(",") if f not in ("--fix-cortex-a53-843419", "-fix-cortex-a53-843419")]
        if flags:
            args.append("-Wl," + ",".join(flags))
    elif arg not in ("-mfix-cortex-a53-843419", "--fix-cortex-a53-843419") and not arg.startswith(("--target=", "-target=")):
        args.append(arg)
os.execv({str(zig)!r}, [{str(zig)!r}, {tool!r}, "-target", {zig_target!r}, *args])
"""
        wrapper.write_text("#!/usr/bin/env python3\nimport os\nimport sys\n" + source, encoding="utf-8")
        wrapper.chmod(0o755)
    return bin_dir


def install_musl_loader(work, arch):
    loader = f'ld-musl-{arch.removesuffix("gc")}.so.1'
    result = run("docker", "create", "--platform", f"linux/{OCI_ARCH[arch]}", "alpine:3.23",
                 capture_output=True, text=True)
    container = result.stdout.strip()
    try:
        run("docker", "cp", "-L", f"{container}:/lib/{loader}", work / loader)
        run("sudo", "install", "-m", "755", work / loader, f"/lib/{loader}")
    finally:
        run("docker", "rm", container, stdout=subprocess.DEVNULL)


def linux_settings(target, work, signing_fixtures):
    arch, _, _, libc = target.split("-")
    install_linux_packages(arch, libc, signing_fixtures)
    key = target.replace("-", "_")
    linker = f"CARGO_TARGET_{key.upper()}_LINKER"
    if libc == "musl":
        bin_dir = zig_compiler(work, arch)
        install_musl_loader(work, arch)
        flags = "-C target-feature=-crt-static"
        return {**HOST_TOOLS, f"CC_{key}": str(bin_dir / "cc"), f"CXX_{key}": str(bin_dir / "c++"),
                f"AR_{key}": str(bin_dir / "ar"), linker: str(bin_dir / "cc"), "RSSN_TEST_CC": str(bin_dir / "cc"),
                "RUSTFLAGS": flags, "RUSTDOCFLAGS": flags}
    if arch == "riscv64gc":
        return {**HOST_TOOLS, f"CC_{key}": "riscv64-linux-gnu-gcc", f"CXX_{key}": "riscv64-linux-gnu-g++",
                f"AR_{key}": "riscv64-linux-gnu-ar", linker: "riscv64-linux-gnu-gcc",
                "RSSN_TEST_CC": "riscv64-linux-gnu-gcc", "QEMU_LD_PREFIX": "/usr/riscv64-linux-gnu",
                "RUSTFLAGS": "-C target-cpu=generic"}
    return {"RSSN_TEST_CC": "cc"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target", choices=sorted(LINUX | DARWIN | WINDOWS))
    parser.add_argument("--signing-fixtures", action="store_true", help="install GPG and OpenSSH for Aevia tests")
    parser.add_argument("--github-env", type=Path, default=os.environ.get("GITHUB_ENV"))
    parser.add_argument("--work-dir", type=Path, default=os.environ.get("RUNNER_TEMP"))
    args = parser.parse_args()
    if (args.target in WINDOWS and os.name == "nt") or (args.target in DARWIN and sys.platform == "darwin"):
        return
    if args.target not in LINUX or sys.platform != "linux":
        parser.error("Use a runner for this OS. Linux target setup needs a Linux host, VM, or WSL instance.")
    if args.github_env is None:
        parser.error("set GITHUB_ENV or pass --github-env to receive the target environment")
    work = Path(tempfile.mkdtemp(prefix="linux-target-", dir=args.work_dir))
    try:
        settings = linux_settings(args.target, work, args.signing_fixtures)
        bazel_env = work / "toolchains.json"
        cargo_runner = f"CARGO_TARGET_{args.target.replace('-', '_').upper()}_RUNNER"
        target_env = {key: value for key, value in settings.items()
                      if key.startswith(("CARGO_TARGET_", "CC_", "CXX_", "AR_"))}
        bazel_env.write_text(json.dumps({args.target: target_env | {cargo_runner: "env"}}), encoding="utf-8")
        with args.github_env.open("a", encoding="utf-8") as stream:
            for key, value in (settings | {"CI_TARGET_ENV": str(bazel_env)}).items():
                stream.write(f"{key}={value}\n")
    except (ValueError, OSError, subprocess.CalledProcessError) as error:
        shutil.rmtree(work)
        parser.exit(1, f"Target setup failed: {error}\n")


if __name__ == "__main__":
    main()
