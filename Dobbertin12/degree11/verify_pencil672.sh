#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
g++ -O3 -std=c++17 -march=native phase656lo_gen.cpp -o "$work/gen"
g++ -O3 -std=c++17 -march=native -fPIC -shared phase576bounds.cpp -o "$work/bounds.so"
g++ -O3 -std=c++17 -march=native filter672.cpp -o "$work/filter"
python3 pencil672.py | tee "$work/classes"
diff -u pencil672_checks.txt "$work/classes"
python3 check_small672.py "$work/gen" "$work/bounds.so" "$work" | tee "$work/small"
diff -u small672_checks.txt "$work/small"
python3 check_medium672.py "$work/gen" "$work/filter" "$work" 0 1 9 10 11 12 13 14 16 17 18 19 20 21 22 23 26 33 34 35 | tee "$work/medium"
diff -u medium672_checks.txt "$work/medium"
