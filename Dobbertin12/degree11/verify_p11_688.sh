#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
g++ -O3 -std=c++17 -march=native pencil11_672.cpp -o "$work/cover"
python3 check_p688eleven.py "$work/cover" | tee "$work/checks"
diff -u pencil11_688_checks.txt "$work/checks"
