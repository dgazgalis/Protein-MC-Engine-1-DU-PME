#!/usr/bin/env bash
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HERE/build_gcc/bin"
mkdir -p "$OUT"
CXX="${CXX:-g++}"
SRCS=(
  "$HERE/src/main.cpp"
  "$HERE/src/config.cpp"
  "$HERE/src/pme.cpp"
  "$HERE/src/system.cpp"
  "$HERE/src/recip.cpp"
  "$HERE/src/engine.cpp"
  "$HERE/src/selftest.cpp"
  "$HERE/src/bench.cpp"
)
FLAGS=(-std=c++17 -O3 -DNDEBUG -Wall -Wextra -fno-fast-math -pthread
       -DPOCKETFFT_NO_MULTITHREADING -DPOCKETFFT_CACHE_SIZE=16
       -I"$HERE/src" -isystem "$HERE/third_party/pocketfft")

"$CXX" "${FLAGS[@]}" "${SRCS[@]}" -o "$OUT/dupme_gcmc"
"$CXX" "${FLAGS[@]}" -march=native "${SRCS[@]}" -o "$OUT/dupme_gcmc_native"
echo "Built $OUT/dupme_gcmc and $OUT/dupme_gcmc_native"
