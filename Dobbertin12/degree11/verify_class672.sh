#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -march=native -O3 equiv672.cpp -o "$tmp/equiv"
cd "$tmp"
python3 "$src/check_high672.py" ./equiv | tee transcript
diff -u "$src/class672_checks.txt" transcript
python3 "$src/census672.py" ./equiv
