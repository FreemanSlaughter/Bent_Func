#!/usr/bin/env bash
# Checks for weight 584 with varying radical. See vary584v.md and balanced584v.md.
# Needs Python 3 with NumPy 2 and g++. About six minutes on one core, including the appended sections.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT

echo "== Classification: check_vary584v.py =="
python3 check_vary584v.py

echo "== Exhaustive scan of four-spaces and six-spaces: check_spaces584v.cpp =="
g++ -O3 -march=native -std=c++17 check_spaces584v.cpp -o "$tmp/spaces584v"
python3 check_vary584v.py --dump | "$tmp/spaces584v"

echo "== Class I at t=1024: check_balanced584v.py =="
python3 check_balanced584v.py

echo "== Classes II and III at t=1024, necessary conditions: check_bal23_584v.py =="
python3 check_bal23_584v.py

echo "== Orthogonal rank-two family on the minimum core at t=1024: check_family584v.py =="
python3 check_family584v.py

echo "All 584v checks passed."

# Appended section: class I at t=992 and t=1056. See biased584v.md. About two minutes.
echo "== Class I, biased T, template and restrictions: check_low584v.py =="
python3 check_low584v.py

echo "== Class I, biased T, level scans: check_scan584v.cpp =="
g++ -O3 -std=c++17 check_scan584v.cpp -o "$tmp/scan584v"
"$tmp/scan584v"

echo "== Class I, biased T, m=512 and large W': check_masks584v.py, check_sw584v.cpp =="
g++ -O3 -std=c++17 check_sw584v.cpp -o "$tmp/sw584v"
python3 check_masks584v.py | "$tmp/sw584v"

echo "== Class I, biased T, last comparison: check_dual584v.py =="
python3 check_dual584v.py

echo "All 584v checks for class I at t=992 and t=1056 passed."

# Appended section: classes II and III at t=1024. See close584v.md. About ten seconds.
echo "== Classes II and III at t=1024, the digit H' on L=1 and the label of P: check_close584v.py =="
python3 check_close584v.py

echo "All 584v checks of close584v.md for classes II and III at t=1024 passed."
