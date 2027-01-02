#!/usr/bin/env bash
# Boundary at weights 680 and 696, including the 696 phase cover.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 check_boundary680.py
cc=(g++ -std=c++17 -O3 -march=native)
"${cc[@]}" cuts_t672.cpp -o "$tmp/cuts"
"${cc[@]}" gen_t672.cpp -o "$tmp/gen"
"${cc[@]}" screen_boundary680.cpp -o "$tmp/screen"
cd "$tmp"
python3 "$src/phase_boundary680.py"
./gen 545 <gena.in 2>counts | ./screen ha >left 2>stats
cat counts stats
[[ $(cat stats) == "stages 60313463 60311705 60063033 472" ]]
python3 "$src/post_boundary680.py"
