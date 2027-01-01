#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
g++ -O3 -march=native -std=c++17 cuts_t672.cpp -o "$work/cuts"
g++ -O3 -march=native -std=c++17 -fPIC -shared b21_scan672.cpp -o "$work/b21.so"
cd "$work"
python3 "$src/prepare_t672.py" b21
python3 -u "$src/check_b21_672.py" | tee "$work/results"
diff -u "$src/b21_672_checks.txt" "$work/results"
