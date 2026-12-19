#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p ../build
g++ -std=c++20 -O3 -march=native cut_check.cpp -o ../build/cut_check
python3 -B cut_models.py > ../build/cases.in
python3 -B run_parallel.py < ../build/cases.in
