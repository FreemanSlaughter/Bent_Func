#!/usr/bin/env bash
# Reproduce the new calculations described in progress640.md.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -std=c++17 -march=native -O3 "$1.cpp" -o "$tmp/$2"
}
compile high640gen phase
compile high640cuts cuts
g++ -O3 -march=native -std=c++17 -shared -fPIC high640pairs.cpp -o "$tmp/pair.so"
python3 check_high640.py "$tmp" "$@"
