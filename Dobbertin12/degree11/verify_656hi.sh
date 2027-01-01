#!/usr/bin/env bash
# Reproduce the checks of class656hi.md, high656hi.md, and joint656hi.md.
# The optional flag --generate recomputes high656hi.json and high656hi_survivors.txt with SciPy,
# and then joint656hi_survivors.txt.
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
g++ -O3 -std=c++17 -shared -fPIC joint656hi.cpp -o "$tmp/joint.so"
python3 check_high656hi.py "$tmp" "$@"
python3 check_joint656hi.py "$tmp" "$@"
