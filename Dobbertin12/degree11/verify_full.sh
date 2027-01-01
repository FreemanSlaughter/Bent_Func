#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
echo 'Weight 1024, variation dimension three'
g++ -O3 -march=native -std=c++17 check_detthree1024.cpp -o "$tmp/prior"
"$tmp/prior" > "$tmp/prior.txt" 2> "$tmp/counts"
awk 'BEGIN { OFS="," } { $1=2*$1; print }' "$tmp/prior.txt" | LC_ALL=C sort > "$tmp/list"
tail -n +2 open1024.csv | diff -u - "$tmp/list"
echo 'Reproduced the original 21 representatives'
python3 check_fullj.py
g++ -O3 -march=native -std=c++17 check_full4_S.cpp -o "$tmp/graph"
"$tmp/graph"
python3 check_fullaff.py 2>&1
g++ -O3 -march=native -std=c++17 check_fulljoint.cpp -o "$tmp/joint"
"$tmp/joint" < open1024.csv > "$tmp/cases"
grep '^row ' "$tmp/cases"
python3 check_fulllast.py < "$tmp/cases"
