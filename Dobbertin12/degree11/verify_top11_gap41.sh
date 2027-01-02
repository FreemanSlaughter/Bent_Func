#!/usr/bin/env bash
# Run from the degree11 directory. Needs Python 3.10+ and g++ with C++17. About five minutes.
# 1. Reruns the support and lift steps of fixedrad_end.md (level8_support, level8_lift.py): the sections of weight
#    at most 14 on an eight-bit level are 10 (level of 136 points) and 12, 14, 14 (level of 120 points).
# 2. Counts the sections of weight at most 20 in the coset of each of them, with the polar scan (top11_gap_fib.cpp)
#    and, for the section of weight 10, by brute force over all quadratic parts (top11_gap_fib_brute.cpp).
# 3. Verifies the exact certificates of top11_gap41.json (check_top11_gap41.py), with negative controls.  The checker
#    reads the lift output and the scan and asserts that they give its constants S1, S2 and LINE1.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
g++ -O3 -std=c++17 -march=native "$here/level8_support.cpp" -o support
g++ -O3 -std=c++17 -march=native -I"$here" "$here/top11_gap_fib.cpp" -o fib
g++ -O3 -std=c++17 -march=native "$here/top11_gap_fib_brute.cpp" -o brute
./support >points 2>counts
python3 "$here/level8_lift.py" >valid
cat valid
test "$(cut -d' ' -f1,2 valid | tr '\n' ' ')" = "10 0 12 1 14 1 14 1 "
./fib 20 <valid | tee fib.txt
grep -qx "line 1 h 10 e 0 level 0 sections of weight <=20: 10@1" fib.txt
grep -qx "line 1 h 10 e 0 level 1 sections of weight <=20: 20@126" fib.txt
head -1 valid >line1
./brute <line1 | tee brute.txt
grep -qx "line 1 h 10 e 0 level 0 sections of weight <=20: 10@1" brute.txt
grep -qx "line 1 h 10 e 0 level 1 sections of weight <=20: 20@126" brute.txt
echo "section facts S1 and S2 as used in check_top11_gap41.py"
cd "$here"
# The checker reads S1 from the lift output and S2 from the scan, and ties LINE1 and its constants to them.
python3 check_top11_gap41.py --valid "$tmp/valid" --fib "$tmp/fib.txt"
