#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
for f in exact three; do
    "${CXX:-g++}" -std=c++20 -O3 "$f.cpp" -o "build/$f"
    "build/$f" 2>&1
done
python3 -B verify.py
