#!/usr/bin/env bash
# Reproduce the finite steps of progress576.md. No solver required.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo "Degree eleven, balanced T at 560"
compile check_j8scan
python3 check_j8.py "$tmp/check_j8scan"
python3 check_j8minimal.py
python3 check_j8heavy.py
echo "Degree nine, residue weight 576"
python3 check_nine576.py
compile check_phase576
g++ -O3 -march=native -std=c++17 -fPIC -shared phase576bounds.cpp -o "$tmp/bounds.so"
python3 check_phase576.py "$tmp/check_phase576" "$tmp/bounds.so" "$tmp"
echo "Class I"
python3 check_nine576i.py "$tmp/I.out"
echo "Class J"
python3 check_nine576j.py
echo "Classes G and H"
python3 check_nine576gh.py "$tmp/bounds.so" "$tmp"
