#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sed 's/704\*N/640*N/' equiv672.cpp > "$tmp/equiv.cpp"
g++ -std=c++17 -O3 "$tmp/equiv.cpp" -o "$tmp/equiv"
python3 check_pencil704.py "$tmp/equiv"
g++ -std=c++17 -O3 pencil704_bounds.cpp -o "$tmp/bounds"
python3 check_pencil704_bounds.py "$tmp/bounds"
