#!/usr/bin/env bash
# Degree nine at weight 656 with least hyperplane section 128 or 192.
# Reproduces the checks of small656lo.md, pencil656lo.md, and medium656lo.md.
# The recorded output is 656lo_checks.txt. The run takes about ten minutes on one core.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -O3 -march=native -std=c++17 phase656lo_gen.cpp -o "$tmp/gen"
g++ -O3 -march=native -std=c++17 -shared -fPIC phase576bounds.cpp -o "$tmp/lib.so"
echo 'Minimum 128'
python3 check_small656lo.py "$tmp/gen" "$tmp/lib.so" "$tmp"
echo 'Minimum 192, classification'
python3 check_pencil656lo.py
echo 'Minimum 192, phase conditions'
python3 check_medium656lo.py "$tmp/gen" "$tmp/lib.so" "$tmp"
echo 'All checks at 656 with minimum 128 or 192 passed'
