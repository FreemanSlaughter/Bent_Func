#!/usr/bin/env bash
# Recheck the last stage independently from the 728 masks and their group endpoints.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -march=native -O3 cuts656hi.cpp -o "$tmp/cuts"
g++ -std=c++17 -march=native -O3 -shared -fPIC finish656.cpp -o "$tmp/finish.so"
python3 check_finish656.py "$tmp"
