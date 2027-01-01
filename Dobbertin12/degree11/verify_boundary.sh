#!/usr/bin/env bash
# Run from any directory. Keep all assertions enabled.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in common384 transverse384 cubicplanes biascells; do
    echo "Checking $name.py"
    python3 "check_$name.py"
done
for name in biascells switch dswitch anchor full532 switch_high; do
    echo "Checking $name.cpp"
    g++ -O3 -std=c++17 -march=native "check_$name.cpp" -o "$tmp/$name"
    "$tmp/$name"
done
