#!/usr/bin/env bash
# Reproduce the new calculations described in progress608.md.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo "Degree nine, weight 608"
python3 check_nine608.py
compile check_phase576
compile check_phase608
g++ -O3 -march=native -std=c++17 -fPIC -shared phase576bounds.cpp -o "$tmp/bounds.so"
python3 check_phase608.py "$tmp/check_phase608" "$tmp/bounds.so" "$tmp"
python3 check_nine608fg.py "$tmp/check_phase576" "$tmp/bounds.so" "$tmp"
compile nine608hi_cost
python3 check_nine608hi.py "$tmp/check_phase576" "$tmp/nine608hi_cost"
echo "Degree eleven, weights 564 and 568"
python3 check_gap564.py
python3 check_vary568.py
compile check_form284
"$tmp/check_form284"
compile check_biased568
"$tmp/check_biased568"
python3 check_gap564_again.py
