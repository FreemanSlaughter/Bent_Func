#!/usr/bin/env bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -f "$build"/{check_axes,check_pencils,check_blocking,new.list,check_split6,check_overlap448,index.out,six.out}; rmdir "$build"' EXIT
python3 lower_bound.py
python3 symmetry/diagproof.py
python3 symmetry/spreadcheck.py
python3 lift/check_kernel.py
python3 degree11/check_linear11.py
python3 degree11/check_missing_cell.py
python3 spectral/check_bounds.py
export OPENBLAS_NUM_THREADS=1
python3 degree11/check_minimum11.py
python3 degree11/check_factor11.py
python3 degree11/check_cells.py
python3 degree11/check_ranks.py
for name in index six; do
    python3 "degree11/check_$name.py" > "$build/$name.out"
    cmp "degree11/$name.out" "$build/$name.out"
    cat "$build/$name.out"
done
for name in nofactor zero4 h1 h2 elliptic4 pair; do
    python3 "degree11/check_$name.py"
done
for name in check_split6 check_overlap448; do
    g++ -std=c++17 -O3 -march=native "degree11/$name.cpp" -o "$build/$name"
    "$build/$name"
done
for name in check_axes check_pencils; do
    g++ -std=c++17 -O3 -march=native "lift/$name.cpp" -o "$build/$name"
    "$build/$name"
done
g++ -std=c++17 -O3 -march=native eight-flat/check_blocking.cpp -o "$build/check_blocking"
"$build/check_blocking" > "$build/new.list"
cmp eight-flat/checked.list "$build/new.list"
echo "Blocking enumeration matches the saved table. Main checks passed. For the full nine-variable orbit calculation run bash degree11/verify_cubics.sh."
