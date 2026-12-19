#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
python3 -B placements.py > build/models.txt
"${CXX:-g++}" -std=c++20 -O3 thirteen.cpp -o build/thirteen
build/thirteen < build/models.txt
python3 -B plane.py
