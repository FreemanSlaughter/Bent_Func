#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
src=$(cd "$(dirname "$0")" && pwd)
build=$(mktemp -d)
trap 'rm -f "$build"/{orbits.txt,weights.txt,stabilizers.txt,aux,qm,pending,check_correction,check_lowdim,check_small,check_last}; rmdir "$build"' EXIT
cd "$build"
cp "$src"/{orbits.txt,weights.txt,stabilizers.txt} .
for name in check_correction check_lowdim check_small check_last; do
    g++ -std=c++17 -O3 -march=native "$src/$name.cpp" -o "$name"
done
python3 "$src/correction_data.py"
./check_correction
python3 "$src/check_flats.py"
python3 "$src/check_lowdim.py" ./check_lowdim
python3 "$src/check_small.py" ./check_lowdim ./check_small
python3 "$src/check_last.py" ./check_lowdim ./check_last
echo "Rank-two calculations finished."
