#!/usr/bin/env bash
# Reproduce the new calculations described in progress640.md.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo 'Minimum 192, two sections of weight 192'
compile check_phase576
compile medium640gen
g++ -O3 -march=native -std=c++17 -fPIC -shared phase576bounds.cpp -o "$tmp/lib.so"
python3 check_medium640.py "$tmp/check_phase576" "$tmp/medium640gen" "$tmp/lib.so" "$tmp"
python3 check_hard640.py "$tmp"
echo 'Minimum 192, two sections of weight 224'
compile nine640high_gen
compile nine640high_filter
g++ -O3 -march=native -std=c++17 -fPIC -shared nine640high_filter.cpp -o "$tmp/cost.so"
python3 check_nine640high.py "$tmp/nine640high_gen" "$tmp/nine640high_filter" "$tmp/cost.so" "$tmp"
