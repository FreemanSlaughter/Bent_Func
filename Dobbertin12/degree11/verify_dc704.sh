#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sed 's/144<=w\&\&w<=208/128<=w\&\&w<=224/' coupled704.cpp > "$tmp/ranks.cpp"
sed 's/344/352/g;s/62/23/g' flats_h10_688.cpp > "$tmp/flats.cpp"
for file in ranks flats; do
    g++ -std=c++17 -O3 "$tmp/$file.cpp" -o "$tmp/$file"
done
python3 check_dc704.py "$tmp/ranks" "$tmp/flats" | tee "$tmp/report"
diff -u dc704_checks.txt "$tmp/report"
