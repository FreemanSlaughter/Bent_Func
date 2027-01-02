#!/usr/bin/env bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
cd "$tmp"
sed 's/704\*N/592*N/' "$src/equiv672.cpp" > equiv.cpp
g++ -O3 -std=c++17 equiv.cpp -o equiv
python3 "$src/check_high728.py" > checks
diff -u "$src/high728_checks.txt" checks
for m in 288 296 304 312
do
    ./equiv < "m$m.in" >> models
done
diff -u "$src/high728_models.txt" models
cat "$src/net728_models.txt" models > united
./equiv < united > joint
diff -u united joint
python3 "$src/check_last_high728.py" > last
diff -u "$src/last_high728_checks.txt" last
