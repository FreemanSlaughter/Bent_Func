#!/usr/bin/env bash
# Run from the degree11 directory. Needs Python 3.10+ and g++ with C++17.
# 1. Reruns the level-gap enumeration of fixedrad_end.md (level8_*) and computes, for every record, the absolute
#    sum L1 of the transform of the active level signed by the correction (top11_gap_l1.cpp).
# 2. Verifies the exact certificates of top11_gap.json (check_top11_gap.py), with negative controls.  The checker
#    reads l1.txt and ties the record constants of the certificates to this enumeration.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
for target in support scan glue; do
  g++ -O3 -std=c++17 -march=native "$here/level8_$target.cpp" -o "$target"
done
g++ -O3 -std=c++17 -march=native -I"$here" "$here/top11_gap_l1.cpp" -o l1
./support >points 2>counts
python3 "$here/level8_lift.py" >valid
./scan 86 <valid >/dev/null
./glue 86 <valid >/dev/null
./l1 <valid | tee l1.txt
grep -qx "n' 496 h 66 records 264 L1 min 11296 max 11296" l1.txt
grep -qx "n' 496 h 86 records 43578 L1 min 13376 max 13376" l1.txt
grep -qx "n' 528 h 82 records 48779 L1 min 13880 max 13880" l1.txt
test "$(grep -c '^n' l1.txt)" -eq 3
echo "record absolute sums as used in check_top11_gap.py"
cd "$here"
# The checker recomputes the record constants (level limit, largest L1) from l1.txt and asserts them.
python3 check_top11_gap.py --l1 "$tmp/l1.txt"
