#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
python3 -c 'import sys; sys.exit("The certificate requires Python assertions.") if not __debug__ else None'
for p in classify audit spectra check_lifts; do
    "${CXX:-g++}" -std=c++17 -O3 -march=native "$p.cpp" -o "$p"
done
python3 check.py
python3 witness.py
./classify >reps.new
cmp reps.new reps.txt
./audit <reps.txt >audit.log
tail -1 audit.log
./spectra 1 122 <reps.txt >profiles.bin 2>profiles.log
./check_lifts <reps.txt | tee certificate.txt
sha256sum -c SHA256SUMS
