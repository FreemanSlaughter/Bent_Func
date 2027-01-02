#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -march=native -O3 corecuts672.cpp -o "$tmp/cuts"
g++ -std=c++17 -march=native -O3 -shared -fPIC high640pairs.cpp -o "$tmp/pair.so"
cd "$tmp"
python3 "$src/check_p10_672.py"
python3 "$src/check_cubic672.py"
