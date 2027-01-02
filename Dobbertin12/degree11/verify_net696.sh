#!/usr/bin/env bash
# Four-pair model of weight 696. See net696.md.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cd "$tmp"
cc=(g++ -std=c++17 -O3 -march=native)
python3 "$src/prepare_net696.py"
"${cc[@]}" "$src/gen_t672.cpp" -o gen
"${cc[@]}" "$src/net696.cpp" -o net
"${cc[@]}" "$src/volumes696.cpp" -o volumes
./gen 7 <genn.in | ./net >ledger
diff -u "$src/net696_checks.txt" ledger
./volumes <ledger
python3 "$src/check_net_low_high680.py"
