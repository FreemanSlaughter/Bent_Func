#!/usr/bin/env bash
# Run from any directory. Intermediate files stay in a temporary directory.
set -euo pipefail
unset PYTHONOPTIMIZE
src=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 PYTHONPATH="$src" OPENBLAS_NUM_THREADS=1
cd "$tmp"
sed 's/704\*N/640*N/' "$src/equiv672.cpp" > equiv.cpp
g++ -O3 -std=c++17 equiv.cpp -o equiv
for i in net inner m296 edge304 large
do
    python3 -u "$src/high704/$i.py"
done
cat net.models inner.models m296.models edge304.models m320.models | ./equiv > result
cmp result "$src/high704_models.txt"
echo 'high 704 verified'
