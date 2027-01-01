#!/usr/bin/env bash
# Reproduce the new calculations described in progress624.md.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo "Degree nine, weight 624"
python3 check_nine624.py
compile check_phase576
compile check_phase608
g++ -O3 -march=native -std=c++17 -fPIC -shared phase576bounds.cpp -o "$tmp/bounds.so"
python3 check_phase624.py "$tmp/check_phase608" "$tmp/bounds.so" "$tmp"
compile nine624d_gen
python3 check_nine624d.py "$tmp/nine624d_gen" "$tmp/bounds.so" "$tmp"
compile nine624e_cost
python3 check_nine624e.py "$tmp/check_phase576" "$tmp/nine624e_cost" "$tmp/final39.txt"
python3 check_last624e.py "$tmp/final39.txt"
echo "Degree eleven, weight 572"
python3 check_vary572.py
python3 check_balanced572.py
compile check_moments572
"$tmp/check_moments572"
python3 check_b572.py
compile check_b572labels
"$tmp/check_b572labels"
compile check_b572switch
"$tmp/check_b572switch" | python3 check_b572dual.py
python3 check_cubic572.py
compile check_cubic572
"$tmp/check_cubic572"
compile check_tail572
"$tmp/check_tail572"
