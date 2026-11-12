#!/usr/bin/env bash
set -euo pipefail
DIR="$(cd "$(dirname "$0")" && pwd)"
if [[ -x /usr/bin/g++ ]]; then
  ASSEMBLY_CXX=/usr/bin/g++
else
  ASSEMBLY_CXX="$(command -v g++)"
fi
"$ASSEMBLY_CXX" -O3 -std=c++17 -march=native -DNDEBUG "$DIR/assembler.cpp" -lz -o "$DIR/assembler"
