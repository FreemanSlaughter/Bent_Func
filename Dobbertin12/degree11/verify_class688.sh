#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 check_high680.py
python3 extra_high680.py
sed 's/704\*N/672*N/' equiv672.cpp > "$tmp/equiv.cpp"
g++ -std=c++17 -O3 "$tmp/equiv.cpp" -o "$tmp/equiv"
cd "$tmp"
python3 "$src/check_high688.py" | tee high
python3 "$src/census688.py" | tee joint
diff -u "$src/high688_checks.txt" high
diff -u "$src/census688_checks.txt" joint
