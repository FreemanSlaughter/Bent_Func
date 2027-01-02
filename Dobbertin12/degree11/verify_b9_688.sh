#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
g++ -O3 -std=c++17 -march=native cuts_t672.cpp -o "$tmp/cuts"
g++ -O3 -std=c++17 -march=native -fPIC -shared b9_688.cpp -o "$tmp/scan.so"
g++ -O3 -std=c++17 -march=native -fPIC -shared moment688.cpp -o "$tmp/moment.so"
g++ -O3 -std=c++17 -march=native -fPIC -shared finish_t672.cpp -o "$tmp/direct.so"
cd "$tmp"
python3 "$src/prepare_b688.py" 9
python3 "$src/check_b9_688.py"
