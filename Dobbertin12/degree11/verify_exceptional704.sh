#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
cd "$tmp"
g++ -O3 -std=c++17 "$src/rank704.cpp" -o rk
g++ -O3 -std=c++17 "$src/cubictop704.cpp" -o cubictop
g++ -O3 -std=c++17 "$src/cubictop704.cpp" -DGENERATORS -o aut
g++ -O3 -std=c++17 "$src/gen_t672.cpp" -DINDEPENDENT704 -DCUBIC_ACTION -o cover
g++ -O3 -std=c++17 "$src/exceptional704.cpp" -march=native -o filter
python3 -u "$src/check_exceptional704.py" | tee counts
diff -u "$src/exceptional704_checks.txt" counts
