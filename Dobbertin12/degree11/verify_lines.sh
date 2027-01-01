#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
g++ -std=c++17 -O3 -march=native check_detproducts.cpp -o "$tmp/products"
"$tmp/products" > "$tmp/data"
g++ -std=c++17 -O3 -march=native check_detline1088.cpp -o "$tmp/prior"
"$tmp/prior" < "$tmp/data" > "$tmp/lines" 2>"$tmp/counts"
sed -n '6,102p' determinant_checks.txt | diff -u - "$tmp/lines"
python3 check_detline_counts.py < "$tmp/lines"
python3 check_line_coverage.py < "$tmp/lines"
python3 check_line_identities.py
for tag in line03one line03 line03tail line21 line30 linerad1088; do
  echo "Checking $tag"
  python3 "check_$tag.py" < "$tmp/data" 2>&1 | sed 's/ *$//'
done
