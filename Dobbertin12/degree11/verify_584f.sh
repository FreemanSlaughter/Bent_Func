#!/usr/bin/env bash
# Reproduce the calculations of form292.md and biased584f.md.
# Progress lines go to standard error. About two minutes on one core.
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
rows() { grep '^ {[0-9]' "$1" | sed 's/,-1}/}/'; }

echo 'Ten-bit classes at weight 292'
build form292 check_form292
"$tmp/form292" 2>/dev/null

echo 'Independent check of the representatives'
python3 check_models292.py

echo 'Discovery without a model file'
build discover292 check_form292 -DDISCOVER
"$tmp/discover292" 2>/dev/null > "$tmp/discover292.txt"
rows "$tmp/discover292.txt" > "$tmp/found292"
rows model292.hpp > "$tmp/listed292"
cmp "$tmp/found292" "$tmp/listed292"
echo "Discovery at 292 reproduces the $(wc -l < "$tmp/found292") listed representatives"

echo 'Regression at weight 288 with the three normal forms'
build discover288 check_form292 -DDISCOVER -DCAP292=288
"$tmp/discover288" 2>/dev/null > "$tmp/discover288.txt"
grep -v '^ {\|^//' "$tmp/discover288.txt"
rows "$tmp/discover288.txt" > "$tmp/found288"
rows model288.hpp > "$tmp/listed288"
cmp "$tmp/found288" "$tmp/listed288"
echo "Discovery at 288 reproduces the $(wc -l < "$tmp/found288") representatives of model288.hpp"

echo 'Negative control: the list at 292 without class 26'
build control292 check_form292 -DOMIT292=26
if "$tmp/control292" > /dev/null 2> "$tmp/control.err"; then
  echo 'The control did not abort'
  exit 1
fi
grep -o 'Unknown invariant 768000000' "$tmp/control.err"

echo 'Fixed radical, weight 584'
build biased584f check_biased584f
"$tmp/biased584f"
