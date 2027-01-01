#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1
python3 -c 'if not __debug__: raise RuntimeError("Enable Python assertions")'
build=$(mktemp -d)
trap 'rm -f "$build"/{quartic8,kzero,sym1024}; rmdir "$build"' EXIT
echo "Checking first1088.py"
python3 check_first1088.py
for name in quartic8 kzero sym1024; do
    echo "Checking $name.cpp"
    g++ -std=c++17 -O3 -march=native "check_$name.cpp" -o "$build/$name"
    "$build/$name"
done
for name in npos1024 scalar1024 ktwo; do
    echo "Checking $name.py"
    python3 "check_$name.py"
done
echo 'Constant-matrix comparisons completed.'
