#!/usr/bin/env bash
# Global exclusion for the minimum nine-flat at w = 792,808,...,952.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
g++ -std=c++17 -O3 -march=native flatodd712.cpp -o "$tmp/flat"
cd "$tmp"
python3 "$src/check_flatodd712.py" | tee checks
diff -u "$src/flatodd712_checks.txt" checks
