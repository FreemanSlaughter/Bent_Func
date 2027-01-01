#!/usr/bin/env bash
# Exact checks for next.md. GNU C++17, Python 3.10+, NumPy.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in planes448 last448 factor512 split512 types512; do
    echo "Checking $name.py"
    python3 "check_$name.py"
done
for name in elliptic844 elliptic66 balanced_one; do
    echo "Checking $name.py"
    python3 "../degree10/check_$name.py"
done
for name in biased536 form272 biased544 fixed544 label544; do
    echo "Checking $name.cpp"
    g++ -O3 -std=c++17 -march=native "check_$name.cpp" -o "$tmp/$name"
    "$tmp/$name" | sed 's/ *$//'
done
for name in fixed544 vary544 bal544 switch544; do
    echo "Checking $name.py"
    python3 "check_$name.py"
done
