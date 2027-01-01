#!/usr/bin/env bash
# Reproduce the checks for weights 552, 556 and the varying radical at 560.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for part in form276.cpp biased552.cpp bal552.cpp bal552.py vary552.py gap556.py signs552.py start560.py 560b260.py vary560_268.py rank8_560.py; do
  echo "Checking $part"
  if [[ "$part" == *.cpp ]]; then
    g++ -std=c++17 -O3 -march=native "check_$part" -o "$tmp/test"
    "$tmp/test"
  else
    python3 "check_$part"
  fi
done
