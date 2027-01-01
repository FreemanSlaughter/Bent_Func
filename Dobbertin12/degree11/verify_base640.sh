#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
echo 'Minimum 128'
g++ -O3 -march=native -std=c++17 small640gen.cpp -o "$tmp/gen"
g++ -O3 -march=native -std=c++17 -shared -fPIC phase576bounds.cpp -o "$tmp/lib.so"
python3 check_small640.py "$tmp/gen" "$tmp/lib.so" "$tmp"
echo 'Minimum 192'
python3 check_pencil640.py
echo 'Minimum 224'
python3 check_triples640.py
g++ -O3 -march=native -std=c++17 check_phase576.cpp -o "$tmp/phases640"
g++ -O3 -march=native -std=c++17 nine608hi_cost.cpp -o "$tmp/cost640"
python3 check_smalltriples640.py "$tmp/phases640" "$tmp/cost640"
