#!/usr/bin/env bash
# Reproduce all four coupling traversals and the independent fixed-point counts.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 gen680.cpp -o "$tmp/gen"
for k in 0 1 2 3; do
    "$tmp/gen" "$k" >/dev/null 2>>"$tmp/gen.log"
    tail -1 "$tmp/gen.log"
done
diff -u phase680gen_checks.txt "$tmp/gen.log"
python3 burnside680.py
