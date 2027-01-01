#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
cd "$(dirname "$0")"
build=$(mktemp -d)
trap 'rm -f "$build"/{star2bal,star2ell,ext1152,final1152,left6,rightboth6}; rmdir "$build"' EXIT
for name in index6 v z4 z2 constant6 star6 lowbal6 ellconst6 plane6 one1152 simple fixed gamma6 factor6 mixedfactor6 pair1152 mixed6 line6; do
    echo "Checking $name"
    python3 "check_$name.py"
done
for name in star2bal ext1152 final1152 left6 rightboth6 star2ell; do
    echo "Checking $name"
    g++ -std=c++17 -O3 -march=native "check_$name.cpp" -o "$build/$name"
    "$build/$name"
done
echo "Rank-six finite checks completed."
