#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
unset PYTHONOPTIMIZE
for check in witness/witness.py witness/scalar.py hyperplane/verify.py hyperplane/nine.py b1codes/fourteen.py b1codes/sixteen.py odd_peak/distance.py b1quartic/endpoint.py b1quartic/complement.py; do
    printf '\n%s\n' "$check"
    python3 -B "$check" > "build/$(basename "$check").out"
    cat "build/$(basename "$check").out"
done
diff -u hyperplane/checked.txt build/verify.py.out
diff -u odd_peak/distance.txt build/distance.py.out
printf '\nb1codes/small.cpp\n'
"${CXX:-g++}" -std=c++20 -O3 b1codes/small.cpp -o build/small
build/small > build/small.out
cat build/small.out
diff -u b1codes/small.txt build/small.out
printf '\nAll checks passed.\n'
