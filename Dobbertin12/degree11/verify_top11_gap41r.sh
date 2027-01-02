#!/usr/bin/env bash
# Run from the degree11 directory. Needs Python 3.10+ and g++ with C++17. About twenty minutes, almost all of it the
# brute force of step 3.
# 1. Reruns the support and lift steps of fixedrad_end.md (level8_support, level8_lift.py): the sections of weight
#    at most 14 on an eight-bit level are 10 (level of 136 points) and 12, 14, 14 (level of 120 points).
# 2. Lists every section of weight at most 28 in the coset of each of them, on both levels, with the polar scan
#    (top11_gap_secscan.cpp, method 1, a few seconds).
# 3. Lists them again by brute force over all quadratic parts (top11_gap_secbrute.cpp, method 2, about five minutes
#    per line).
# 4. Verifies the exact certificates of top11_gap41r.json (check_top11_gap41r.py), with negative controls.  The
#    checker asserts that the two lists agree, recomputes every weight and transform, derives every configuration,
#    and checks each alignment value against a direct ten-bit transform.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
g++ -O3 -std=c++17 -march=native "$here/level8_support.cpp" -o support
g++ -O3 -std=c++17 -march=native -I"$here" "$here/top11_gap_secscan.cpp" -o secscan
g++ -O3 -std=c++17 -march=native "$here/top11_gap_secbrute.cpp" -o secbrute
./support >points 2>counts
python3 "$here/level8_lift.py" >valid
cat valid
test "$(cut -d' ' -f1,2 valid | tr '\n' ' ')" = "10 0 12 1 14 1 14 1 "
./secscan 28 <valid >scan.txt
grep '^total' scan.txt
./secbrute 28 <valid >brute.txt
grep '^total' brute.txt
cmp <(sort scan.txt) <(sort brute.txt)
echo "the two section lists are identical as sets of lines"
cd "$here"
python3 check_top11_gap41r.py --valid "$tmp/valid" --scan "$tmp/scan.txt" --brute "$tmp/brute.txt"
