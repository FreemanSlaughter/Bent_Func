#!/usr/bin/env bash
# Reproduce the new calculations described in progress640.md.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo 'Fixed radical, weight 576'
compile check_form288
"$tmp/check_form288"
compile check_biased576
"$tmp/check_biased576"
echo 'Varying radical, weight 576'
python3 check_vary576.py
python3 check_balanced576.py
python3 check_low576.py
compile check_scan576
"$tmp/check_scan576"
compile check_sw576
python3 check_masks576.py | "$tmp/check_sw576"
python3 check_dual576.py
