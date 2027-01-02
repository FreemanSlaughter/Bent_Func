#!/usr/bin/env bash
# Reproduce the classification of form304.md and the coset test of fixedrad_uniform.md
# through weight 304. Progress lines go to standard error.
# About twenty-five minutes on one core, below 1 GB.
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

echo 'Ten-bit classes at weight 304'
build form304 check_form304
"$tmp/form304" 2>/dev/null

echo 'Independent check of the representatives, summary lines'
python3 check_models292.py model304.hpp 304 66 > "$tmp/models304.txt"
grep -c '^class [0-9]*: weight 304' "$tmp/models304.txt"
grep 'share\|verified' "$tmp/models304.txt"

echo 'Negative control: the list at 304 without class 1'
build control304 check_form304 -DOMIT292=1
if "$tmp/control304" > /dev/null 2> "$tmp/control.err"; then
  echo 'The control did not abort'
  exit 1
fi
grep -o 'Unknown invariant [0-9]*' "$tmp/control.err"

echo 'Uniform tests on the cosets of all classes through 304, table by weight'
build cosets check_fixedrad_cosets -DWITH304
"$tmp/cosets" summary
