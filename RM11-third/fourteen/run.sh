#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p ../build
g++ -std=c++20 -O3 fibers.cpp -o ../build/fibers
../build/fibers
