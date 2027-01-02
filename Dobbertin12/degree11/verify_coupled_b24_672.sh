#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cc=(g++ -std=c++17 -O3 -march=native)
"${cc[@]}" cuts_t672.cpp -o "$work/cuts"
"${cc[@]}" -shared -fPIC coupled_b24_672.cpp -o "$work/coupled.so"
cd "$work"
python3 "$src/prepare_t672.py" b24
python3 "$src/check_coupled_b24_672.py"
