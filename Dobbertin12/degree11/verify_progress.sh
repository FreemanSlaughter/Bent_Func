#!/usr/bin/env bash
# Run from any directory, using GNU C++17 and Python 3.10+ with NumPy.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for name in form268 b536proj cells532; do
    echo "Checking $name.cpp"
    g++ -O3 -std=c++17 -march=native "check_$name.cpp" -o "$tmp/$name"
    if [[ $name == cells532 ]]; then
        "$tmp/$name" > "$tmp/cells"
        python3 check_cells532.py "$tmp/cells"
        python3 check_cells532zero.py "$tmp/cells.surv"
    else
        "$tmp/$name" | sed 's/ *$//'
    fi
done
for name in b536 gap540 r10b54end cubicplanes cubicflat cubicfactor cosets; do
    echo "Checking $name.py"
    python3 "check_$name.py"
done
echo 'Checking elliptic_one.py'
python3 ../degree10/check_elliptic_one.py
echo "Checking sparse16"
g++ -O3 -std=c++17 -march=native check_sparse16.cpp -o "$tmp/sparse16"
"$tmp/sparse16" | python3 check_sparse16.py
