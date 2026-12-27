#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native profiles.cpp -o profiles
./profiles <../reps.txt >alt.log
cmp profiles.bin ../profiles.bin
sha256sum profiles.bin
