#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
cd "$tmp"
sed 's/704\*N/624*N/' "$src/equiv672.cpp" > equiv.cpp
g++ -O3 -std=c++17 equiv.cpp -o equiv
python3 "$src/check_high712.py" > checks
diff -u "$src/high712_checks.txt" checks
./equiv < res > models
diff -u "$src/high712_models.txt" models
