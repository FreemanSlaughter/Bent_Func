#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 pencil688.py | tee "$work/classes"
diff -u pencil688_checks.txt "$work/classes"
g++ -O3 -std=c++17 -march=native phase656lo_gen.cpp -o "$work/gen"
g++ -O3 -std=c++17 -march=native -fPIC -shared phase576bounds.cpp -o "$work/bounds.so"
g++ -O3 -std=c++17 -march=native p672ten.cpp -o "$work/ten"
python3 check_p688ten.py "$work/gen" "$work/bounds.so" "$work/ten" "$work" | tee "$work/results"
diff -u p688ten_checks.txt "$work/results"
