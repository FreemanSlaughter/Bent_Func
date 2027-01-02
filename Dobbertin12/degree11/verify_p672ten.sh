#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
g++ -O3 -std=c++17 -march=native p672ten.cpp -o "$work/ten"
python3 check_p672ten.py "$work/ten" "$work" | tee "$work/results"
diff -u p672ten_checks.txt "$work/results"
