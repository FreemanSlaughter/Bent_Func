#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build/search
for code in rotation group; do
    "${CXX:-g++}" -O3 -march=native -std=c++20 "$code.cpp" -o "build/search/$code"
done
cd build/search
./rotation 5000 100000 134299 2>rotation.trace
for i in 0 1 2 3; do
    ./group "$i" 1000 100000 989891 2>"group$i.trace"
done
for s in best*.txt; do diff -u "../../$s" "$s"; done
