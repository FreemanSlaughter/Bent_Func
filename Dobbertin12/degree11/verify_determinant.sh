#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
compile() {
  g++ -std=c++17 -O3 -march=native "check_$1.cpp" -o "$tmp/$1"
}
lines1088() {
  echo 'Weight 1088, variation dimension one'
  compile detproducts
  compile detline1088
  "$tmp/detproducts" > "$tmp/products"
  "$tmp/detline1088" < "$tmp/products" > "$tmp/lines"
  cat "$tmp/lines"
  python3 check_detline_counts.py < "$tmp/lines"
}
lines1024() {
  echo 'Weight 1024, variation dimension one'
  compile bal_line
  compile detline1024
  "$tmp/bal_line" > "$tmp/rows"
  "$tmp/detline1024" < "$tmp/rows"
  compile detline_tail1024
  "$tmp/detline_tail1024" < "$tmp/rows"
  python3 check_sixsign8.py
}
planes() {
  echo 'Weight 1024, variation dimension two'
  compile detplane1024
  "$tmp/detplane1024"
  echo "Weight 1024, variation dimension three"
  compile detthree1024
  "$tmp/detthree1024"
  echo 'Weight 1088, variation dimension two'
  python3 check_detplane_inputs.py > "$tmp/input"
  compile detplane1088
  "$tmp/detplane1088" < "$tmp/input" > "$tmp/planes"
  cat "$tmp/planes"
  compile detplane_zero
  "$tmp/detplane_zero" < "$tmp/planes" | python3 check_detplane_zero.py
  compile detplane_off
  "$tmp/detplane_off" < "$tmp/planes"
  python3 check_detplane_tail.py
}
if (( $# )); then
  case "$1" in
    lines1088|lines1024|planes) "$1" 2>&1 | sed 's/ *$//' ;;
    *) exit 1 ;;
  esac
else
  for group in lines1088 lines1024 planes; do
    bash verify_determinant.sh "$group"
  done
fi
