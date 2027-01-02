#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
g++ -std=c++17 -O3 -DCUBIC_ACTION gen_t672.cpp -o "$tmp/cover"
g++ -std=c++17 -O3 cubictop704.cpp -o "$tmp/cubictop"
g++ -std=c++17 -O3 -DGENERATORS cubictop704.cpp -o "$tmp/aut"
g++ -std=c++17 -O3 period704.cpp -o "$tmp/filter"
cd "$tmp"
python3 "$src/check_period704.py" | tee counts
diff -u "$src/period704_checks.txt" counts
