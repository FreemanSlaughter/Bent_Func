#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
g++ -O3 -march=native -std=c++17 cuts_t672.cpp -o "$work/cuts"
g++ -O3 -march=native -std=c++17 -fPIC -shared joint656hi.cpp -o "$work/joint.so"
cd "$work"
python3 "$src/prepare_t672.py" b24
python3 "$src/check_b24pair672.py"
