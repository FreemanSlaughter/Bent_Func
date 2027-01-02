#!/usr/bin/env bash
# The section cuts, the weight-680 exclusion and the multiweight disjoint-triples theorem.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
case ${1:-all} in
  all|classes|680|triples) ;;
  *) echo "usage: bash verify_680.sh [classes|680|triples]" >&2; exit 2;;
esac
cd "$tmp"
python3 "$src/check_680.py"
if [[ ${1:-all} != triples ]]; then
    python3 "$src/check_high680.py"
    python3 "$src/check_boundary680.py"
    python3 "$src/extra_high680.py"
    python3 "$src/check_inactive680.py"
fi
if [[ ${1:-all} == classes ]]; then exit 0; fi
python3 "$src/burnside680.py"
flags=(-std=c++17 -O3 -march=native)
g++ "${flags[@]}" "$src/gen680.cpp" -o gen
g++ "${flags[@]}" "$src/screen_t672.cpp" -o screen
expected=('66840 66722 41952 0' '2215742 2215331 1776029 0'
          '11746768 11745466 8481507 0' '6429676 6429263 4724982 0')
for k in 0 1 2 3; do
    if [[ ${1:-all} == 680 && $k != 1 ]]; then continue; fi
    w=696
    if [[ $k == 1 ]]; then w=680; fi
    ./gen "$k" 2>>gen.log | ./screen "h$k" "$w" >left 2>stats
    echo "rank $k, lower endpoint $w"
    cat stats
    [[ $(cat stats) == "stages ${expected[$k]}" && ! -s left ]]
done
if [[ ${1:-all} != 680 ]]; then diff -u "$src/phase680gen_checks.txt" gen.log; fi
