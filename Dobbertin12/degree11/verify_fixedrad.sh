#!/usr/bin/env bash
# Reproduce the calculations of form296.md and fixedrad_uniform.md.
# Progress lines go to standard error. About four minutes on one core.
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

echo 'Ten-bit classes at weight 296'
build form296 check_form296
"$tmp/form296" 2>/dev/null

echo 'Independent check of the representatives'
python3 check_models292.py model296.hpp 296

echo 'Discovery without a model file'
build discover296 check_form296 -DDISCOVER
"$tmp/discover296" 2>/dev/null > "$tmp/discover296.txt"
rows "$tmp/discover296.txt" > "$tmp/found296"
rows model296.hpp > "$tmp/listed296"
cmp "$tmp/found296" "$tmp/listed296"
echo "Discovery at 296 reproduces the $(wc -l < "$tmp/found296") listed representatives"

echo 'Negative control: the list at 296 without class 61'
build control296 check_form296 -DOMIT292=61
if "$tmp/control296" > /dev/null 2> "$tmp/control.err"; then
  echo 'The control did not abort'
  exit 1
fi
grep -o 'Unknown invariant [0-9]*' "$tmp/control.err"

echo 'Uniform tests on the cosets of all classes through 296'
build cosets check_fixedrad_cosets -DWITH296
"$tmp/cosets"
