#!/bin/bash
# Run from degree11 with NumPy 2 and assertions enabled.
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
d=$(mktemp -d)
trap 'rm -rf "$d"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python3 check_biased580.py | sed "/^Setup for biased parity /d"
for src in check_b580 check_b580norm check_b580forms check_b580high; do
  g++ -O3 -std=c++17 -march=native "$src.cpp" -o "$d/$src"
done
"$d/check_b580norm" 2>"$d/norm.log" >"$d/cub.log"
sed "s/ *$//" "$d/norm.log"
python3 check_b580flat.py "$d" config
"$d/check_b580forms" <"$d/cfg" >"$d/sol"
python3 check_b580flat.py "$d" verify
"$d/check_b580high" | tee "$d/high"
test "$(wc -l <"$d/high")" = 2
for c in 0 1; do
  "$d/check_b580" "$c" >"$d/rr$c" 2>>"$d/rr.log"
done
cat "$d/rr.log"
python3 check_b580dual.py "$d"
