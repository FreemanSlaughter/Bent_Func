#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
cd "$tmp"
sed 's/344/352/g;s/62/28/g' "$src/flats_h10_688.cpp" > flat.cpp
g++ -O3 -std=c++17 flat.cpp -o flats
g++ -O3 -std=c++17 "$src/coupled704.cpp" -o ranks
python3 "$src/check_even704.py" ./ranks ./flats | tee output
diff -u "$src/even704_checks.txt" output
