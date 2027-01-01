#!/usr/bin/env bash
# Reproduce the finite steps of progress560.md. No solver required.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo "Checking core quartics"
compile check_form280
"$tmp/check_form280"
echo "Checking the biased branch"
compile check_biased560
"$tmp/check_biased560"
echo "Checking the balanced branch"
compile check_sets18
compile check_recon18
for n in 12 14 16 18; do
  echo "Support size $n"
  "$tmp/check_sets18" "$n" | "$tmp/check_recon18" "$n"
done
compile check_bal560
"$tmp/check_bal560"
python3 check_bal560.py
python3 check_corr568.py
echo "Checking balanced varying rank two"
compile check_j2moments
"$tmp/check_j2moments"
python3 check_j2balanced.py
echo "Checking degree ten"
python3 ../degree10/check_balanced_two.py
python3 ../degree10/check_balanced_aff.py
echo "Checking degree nine"
compile check_nine544
g++ -O3 -march=native -std=c++17 -shared -fPIC nine544bounds.cpp -o "$tmp/nine544.so"
"$tmp/check_nine544" | python3 check_nine544.py "$tmp/nine544.so"
python3 check_nine544five.py
python3 check_nine544mixed.py
python3 check_nine544last.py
python3 check_nine576.py
python3 check_nine632.py
