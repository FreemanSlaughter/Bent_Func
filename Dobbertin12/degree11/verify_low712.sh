#!/usr/bin/env bash
# Reproduce the low hyperplane and affine-factor cases at weight 712.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
sed 's/704\*N/624*N/' equiv672.cpp > "$tmp/equiv.cpp"
g++ -O3 -std=c++17 "$tmp/equiv.cpp" -o "$tmp/equiv"
cd "$tmp"
python3 "$src/check_low712.py" | tee checks
diff -u "$src/low712_checks.txt" checks
