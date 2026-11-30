#!/usr/bin/env bash
# Configure and verify the Linux ABI used by Cargo and by child processes.
set -euo pipefail

target=${1:?pass a Rust target triple}
arch=${target%%-*}
key=${target//-/_}

packages=(build-essential cmake ninja-build fontconfig libfontconfig1-dev)
if [[ "$arch" == riscv64gc ]]; then
  packages+=(qemu-user-static binfmt-support)
  if [[ "$target" == *-gnu ]]; then
    packages+=(gcc-riscv64-linux-gnu g++-riscv64-linux-gnu)
  fi
elif [[ "$target" == *-gnu ]]; then
  packages+=(libvulkan1 mesa-vulkan-drivers)
fi
sudo apt-get update
sudo apt-get install -y "${packages[@]}"

if [[ "$arch" == riscv64gc ]]; then
  # binfmt also handles binaries spawned by integration tests.
  sudo update-binfmts --enable qemu-riscv64
  grep -qx enabled /proc/sys/fs/binfmt_misc/qemu-riscv64
fi

work=$(mktemp -d "$RUNNER_TEMP/linux-target.XXXXXX")
settings="$work/environment"
: > "$settings"
if [[ "$target" == *-musl ]]; then
  zig_version=0.15.2
  host=$(uname -m)
  case "$host" in
    x86_64) checksum=02aa270f183da276e5b5920b1dac44a63f1a49e55050ebde3aecc9eb82f93239 ;;
    aarch64) checksum=958ed7d1e00d0ea76590d27666efbf7a932281b3d7ba0c6b01b0ff26498f667f ;;
    *) exit 1 ;;
  esac
  archive="zig-$host-linux-$zig_version.tar.xz"
  curl --fail --location --retry 3 -o "$work/$archive" "https://ziglang.org/download/$zig_version/$archive"
  printf '%s  %s\n' "$checksum" "$work/$archive" | sha256sum --check
  tar -xf "$work/$archive" -C "$work"
  zig="$work/${archive%.tar.xz}/zig"

  case "$arch" in
    x86_64) oci_arch=amd64 ;;
    aarch64) oci_arch=arm64 ;;
    riscv64gc) oci_arch=riscv64; arch=riscv64 ;;
    *) exit 1 ;;
  esac
  mkdir "$work/bin"
  for tool in cc c++; do
    cat > "$work/bin/$tool" <<'WRAPPER'
#!/usr/bin/env bash
set -euo pipefail
# cc-rs and CMake can supply LLVM triples. Zig uses arch-os-abi.
args=()
while (( $# )); do
  case "$1" in
    --target=*|-target=*) shift ;;
    --target|-target) shift 2 ;;
    *) args+=("$1"); shift ;;
  esac
done
WRAPPER
    # shellcheck disable=SC2016 # The generated wrapper expands args.
    printf 'exec %q %q -target %q "${args[@]}"\n' "$zig" "$tool" "$arch-linux-musl" >> "$work/bin/$tool"
  done
  printf '#!/usr/bin/env bash\nexec %q ar "$@"\n' "$zig" > "$work/bin/ar"
  chmod +x "$work/bin/"{cc,c++,ar}
  # Dynamic musl lets RSSN exercise dlopen and produce shared-library packages.
  loader="ld-musl-$arch.so.1"
  container=$(docker create --platform "linux/$oci_arch" alpine:3.23)
  trap 'docker rm "$container" >/dev/null' EXIT
  docker cp -L "$container:/lib/$loader" "$work/$loader"
  sudo install -m 755 "$work/$loader" "/lib/$loader"
  docker rm "$container"
  trap - EXIT

  {
    printf 'CC_%s=%s/bin/cc\nCXX_%s=%s/bin/c++\nAR_%s=%s/bin/ar\n' "$key" "$work" "$key" "$work" "$key" "$work"
    printf 'CARGO_TARGET_%s_LINKER=%s/bin/cc\n' "${key^^}" "$work"
    printf 'HOST_CC=gcc\nHOST_CXX=g++\nHOST_AR=ar\n'
    printf 'RSSN_TEST_CC=%s/bin/cc\n' "$work"
    printf 'RUSTFLAGS=-C target-feature=-crt-static\nRUSTDOCFLAGS=-C target-feature=-crt-static\n'
  } >> "$settings"
elif [[ "$arch" == riscv64gc ]]; then
  {
    printf 'CC_%s=riscv64-linux-gnu-gcc\nCXX_%s=riscv64-linux-gnu-g++\nAR_%s=riscv64-linux-gnu-ar\n' "$key" "$key" "$key"
    printf 'CARGO_TARGET_%s_LINKER=riscv64-linux-gnu-gcc\n' "${key^^}"
    printf 'RSSN_TEST_CC=riscv64-linux-gnu-gcc\n'
    printf 'HOST_CC=gcc\nHOST_CXX=g++\nHOST_AR=ar\nQEMU_LD_PREFIX=/usr/riscv64-linux-gnu\nRUSTFLAGS=-C target-cpu=generic\n'
  } >> "$settings"
else
  printf 'RSSN_TEST_CC=cc\n' >> "$settings"
fi

cat "$settings" >> "$GITHUB_ENV"
