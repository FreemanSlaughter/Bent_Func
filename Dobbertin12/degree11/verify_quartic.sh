#!/usr/bin/env bash
# Weight 548. Python 3.10+, NumPy 2, SciPy, GNU C++17.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for part in u640.cpp label548.py label576.cpp label448_548.py outer548.cpp switchzero548.cpp bal548.py close548.cpp close548.py flat548.py label384.py mix384.py joint384.cpp plane548.py zeroj548.cpp free384.cpp; do
  echo "Checking $part"
  if [[ "$part" == *.cpp ]]; then
    g++ -std=c++17 -O3 -march=native "check_$part" -o "$tmp/test"
    if [[ "$part" == close548.cpp ]]; then
       "$tmp/test" "$tmp/rows"
    elif [[ "$part" == free384.cpp ]]; then
       ids=()
       for i in 0 1 2 3 4; do
          "$tmp/test" "$i" > "$tmp/free$i" &
          ids+=("$!")
       done
       for pid in "${ids[@]}"; do wait "$pid"; done
       for i in 0 1 2 3 4; do cat "$tmp/free$i"; done
    else
       "$tmp/test"
    fi
  elif [[ "$part" == close548.py ]]; then
    python3 "check_$part" "$tmp/rows"
  else
    python3 "check_$part"
  fi
done
