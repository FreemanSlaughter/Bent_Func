#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# For a word of weight 688 the zero-frequency Walsh coefficient is 672.
sed 's/704\*N/672*N/' equiv672.cpp > "$tmp/equiv.cpp"
g++ -O3 -std=c++17 "$tmp/equiv.cpp" -o "$tmp/equiv"
cd "$tmp"
python3 "$src/check_boundary688.py"
