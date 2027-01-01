#!/usr/bin/env bash
# Weight 544, u=448. Python 3.10+, NumPy 2 and GNU C++17.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for part in m384 polar640 constant640 affine640 constant448 switch5 family448 slopes448 sparse448 decomp448; do
  if [[ -f "check_$part.cpp" ]]; then
    echo "Checking $part.cpp"
    if [[ "$part" == slopes448 ]]; then
      python3 orbits448.py > "$tmp/orbits448.hpp"
    fi
    g++ -std=c++17 -O3 -march=native -I"$tmp" "check_$part.cpp" -o "$tmp/$part"
    "$tmp/$part"
  else
    echo "Checking $part.py"
    python3 "check_$part.py"
  fi
done
echo 'Checking model548.py'
python3 check_model548.py
