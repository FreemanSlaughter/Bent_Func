#!/usr/bin/env bash
# New checks for models.md. Run with Python 3.10+, NumPy 2+, GNU C++17.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
echo 'Checking typeii512.py'
python3 check_typeii512.py
echo 'Checking typei512.cpp and typei512.py'
g++ -O3 -std=c++17 check_typei512.cpp -o "$tmp/typei"
"$tmp/typei" | python3 check_typei512.py
echo 'Checking elliptic862.py'
python3 ../degree10/check_elliptic862.py
echo 'Checking close544.cpp and close544.py'
g++ -O3 -march=native -std=c++17 check_close544.cpp -o "$tmp/close544"
"$tmp/close544" "$tmp/pairs"
python3 check_close544.py "$tmp/pairs"
echo 'Checking class0.py and class0.cpp'
python3 check_class0.py
g++ -O3 -march=native -std=c++17 check_class0.cpp -o "$tmp/class0"
"$tmp/class0"
echo 'Checking labels_next.cpp'
g++ -O3 -march=native -std=c++17 check_labels_next.cpp -o "$tmp/labels"
"$tmp/labels"
echo 'Checking pure512.py'
python3 check_pure512.py
echo 'Checking switch512.py'
python3 check_switch512.py
echo 'Checking labels_ten.cpp'
g++ -O3 -march=native -std=c++17 check_labels_ten.cpp -o "$tmp/ten"
"$tmp/ten"
echo 'Checking pure448.py, volume448.py and label448.py'
python3 check_pure448.py
python3 check_volume448.py
python3 check_label448.py
echo 'Checking six448.cpp and six448.py'
g++ -O3 -march=native -std=c++17 check_six448.cpp -o "$tmp/six"
python3 check_six448.py "$tmp/six"
