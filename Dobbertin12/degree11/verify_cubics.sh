#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
build=$(mktemp -d)
trap 'rm -f "$build"/{orbits,weights,check_moments,corrections,orbits.txt,weights.txt,aux,qm,joint}; rmdir "$build"' EXIT
cd "$build"
for name in orbits weights check_moments; do
    g++ -std=c++17 -O3 -march=native "$src/$name.cpp" -o "$name"
done
./orbits > orbits.txt
cmp orbits.txt "$src/orbits.txt"
./weights < orbits.txt > weights.txt
cmp weights.txt "$src/weights.txt"
python3 "$src/moments.py"
./check_moments
echo "All class, weight and moment checks passed. See cubic9.md for the analytic steps."
