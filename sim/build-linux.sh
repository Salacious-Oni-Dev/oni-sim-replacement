#!/usr/bin/env bash
# Builds the custom SimDLL for Linux as sim/build/libSimDLL.so. Same source, version string and
# arithmetic flags as build.sh (see the notes there, -ffp-contract=off above all); only the
# toolchain and the output differ. The Win32 calls map to POSIX in win32_compat.h.
#
# Not a shipped artefact: the Windows SimDLL.dll from build.sh stays the release build, and its
# bytes do not change with this file.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
BASE=$(grep -v '^#' VERSION | tr -d '[:space:]')
REV=$(git rev-list --count HEAD 2>/dev/null || echo 0)
SHA=$(git rev-parse --short=7 HEAD 2>/dev/null || echo unknown)
DIRTY=""
[ -n "$(git status --porcelain 2>/dev/null)" ] && DIRTY="*"
TUNE_FLAGS=()
TUNED=""
if [ -n "${ONI_TUNABLES_CFG:-}" ]; then
  python3 tunables_cfg.py tunables.def "$ONI_TUNABLES_CFG" build/tunables_override.h
  TUNE_FLAGS=(-DONI_TUNABLES_OVERRIDE_HEADER="\"$(pwd)/build/tunables_override.h\"")
  TUNED=".tuned-$(sha256sum "$ONI_TUNABLES_CFG" | cut -c1-8)"
fi
VERSION="${BASE}.${REV}+${SHA}${TUNED}${DIRTY}"
echo "version: $VERSION"
g++ -O3 -march=x86-64-v2 -ffp-contract=off -std=c++17 -shared -fPIC -fvisibility=hidden \
  -static-libgcc -static-libstdc++ \
  -Wall -Wextra \
  -DONI_SIM_VERSION_STRING="\"$VERSION\"" \
  "${TUNE_FLAGS[@]}" \
  -o build/libSimDLL.so simdll.cpp \
  -pthread
echo "built sim/build/libSimDLL.so  ($VERSION)"
