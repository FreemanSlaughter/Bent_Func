#!/usr/bin/env bash
# Run from the degree11 directory. Needs Python 3.10+ and g++ with C++17.
# 1. Reruns the level-gap enumeration of fixedrad_end.md (level8_*), top11_gap_l1.cpp (record weights and L1), and
#    top11_c51_l1n.cpp (every class-232 record on every isotropic plane and coset, about 90 seconds).
# 2. Verifies the exact certificates of top11_c51.json (check_top11_c51.py), with the record weights and the largest
#    L1 outside E read from these outputs, and its negative controls.
# 3. Recomputes the section floors of Lemma 2 by exact six-bit minima (top11_c51_six.py).
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
for target in support scan glue; do
  g++ -O3 -std=c++17 -march=native "$here/level8_$target.cpp" -o "$target"
done
g++ -O3 -std=c++17 -march=native -I"$here" "$here/top11_gap_l1.cpp" -o l1
g++ -O3 -std=c++17 -march=native -I"$here" "$here/top11_c51_l1n.cpp" -o l1n
./support >points 2>counts
python3 "$here/level8_lift.py" >valid
./scan 86 <valid >/dev/null
./glue 86 <valid >/dev/null
./l1 <valid >l1.txt
./l1n <valid | tee l1n.txt
grep -qx "largest L1N nE 112 11808" l1n.txt
grep -qx "largest L1N nE 128 11744" l1n.txt
test "$(grep -c '^largest' l1n.txt)" -eq 2
cd "$here"
python3 check_top11_c51.py --l1 "$tmp/l1.txt" --l1n "$tmp/l1n.txt"
python3 top11_c51_six.py
