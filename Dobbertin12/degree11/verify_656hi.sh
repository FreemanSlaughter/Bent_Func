#!/usr/bin/env bash
# Reproduce class656hi.md, high656hi.md and finish656.md.
# --generate rebuilds the phase multipliers and endpoints using SciPy.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_class656hi.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -march=native -O3 gen656hi.cpp -o "$tmp/phase"
g++ -std=c++17 -march=native -O3 cuts656hi.cpp -o "$tmp/cuts"
g++ -O3 -march=native -std=c++17 -shared -fPIC high640pairs.cpp -o "$tmp/pair.so"
python3 check_high656hi.py "$tmp" "$@"
bash verify_finish656.sh
