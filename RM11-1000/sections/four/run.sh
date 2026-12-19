#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
g++ -std=c++20 -O3 -march=native zero.cpp -o build/zero
build/zero
python3 -B two.py
