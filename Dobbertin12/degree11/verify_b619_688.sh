#!/usr/bin/env bash
# Verify the transverse comparison on selected ten-coordinate boundary models.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [[ $# == 0 ]]; then set -- 6 7 8 19 20 22 23 27 28 29; fi
g++ -std=c++17 -O3 -march=native flats_h10_688.cpp -o "$tmp/flats"
g++ -std=c++17 -O3 -march=native supports_b619_688.cpp -o "$tmp/supports"
cd "$tmp"
python3 "$src/check_b619_688.py" prepare "$@"
python3 "$src/check_b619_688.py" verify "$@"
