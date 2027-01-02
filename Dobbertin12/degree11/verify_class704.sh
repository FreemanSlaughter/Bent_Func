#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
cd "$tmp"
sed 's/704\*N/640*N/' "$src/equiv672.cpp" > equiv.cpp
g++ -O3 -std=c++17 equiv.cpp -o equiv
python3 "$src/census704.py" > census
diff -u "$src/census704_checks.txt" census
tail -n 11 census
