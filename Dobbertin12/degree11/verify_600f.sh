#!/usr/bin/env bash
# Reproduce the classification of form300.md, which fixedrad_uniform.md uses at w=600.
# Progress lines go to standard error. About twenty minutes on one core, below 1 GB.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
build() {
  local out=$1 src=$2
  shift 2
  g++ -O3 -march=native -std=c++17 "$@" "$src.cpp" -o "$tmp/$out"
}

echo 'Ten-bit classes at weight 300'
build form300 check_form300
"$tmp/form300" 2>/dev/null

echo 'Independent check of the representatives'
python3 check_models292.py model300.hpp 300 66

echo 'Regression: cutoff 66 and four normal forms at total 296, without a model file'
build regress296 check_regress296
"$tmp/regress296" 2>/dev/null | grep -v '^ {\|^//\|^Class'

echo 'Negative control: the list at 300 without class 1'
build control300 check_form300 -DOMIT292=1
if "$tmp/control300" > /dev/null 2> "$tmp/control.err"; then
  echo 'The control did not abort'
  exit 1
fi
grep -o 'Unknown invariant [0-9]*' "$tmp/control.err"
