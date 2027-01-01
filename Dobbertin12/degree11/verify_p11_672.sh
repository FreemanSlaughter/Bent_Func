#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
g++ -O3 -std=c++17 -march=native pencil11_672.cpp -o "$work/cover"
python3 check_p672eleven.py "$work/cover" "$work" "$@" | tee "$work/checks"
if [ "$#" = 0 ]; then
    diff -u pencil11_672_checks.txt "$work/checks"
fi
