#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
python3 fibres_high728.py > "$tmp/checks"
g++ -std=c++17 -O3 -march=native fibres_high728.cpp -o "$tmp/fibres"
"$tmp/fibres" < high728_models.txt >> "$tmp/checks"
diff -u fibres_high728_checks.txt "$tmp/checks"
