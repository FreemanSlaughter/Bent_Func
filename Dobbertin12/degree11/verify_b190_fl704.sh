#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -DGENERATORS cubictop704.cpp -o "$tmp/group"
g++ -std=c++17 -O3 -mbmi2 gen_fp704.cpp -o "$tmp/gen"
g++ -std=c++17 -O3 -mavx2 b190_fl704.cpp -o "$tmp/scan"
sed -n '191p' boundary704_models.txt | "$tmp/group" > "$tmp/row"
{ awk '{for(i=1;i<=2+$2;i++)printf "%d ",$i; print ""}' "$tmp/row"
  "$tmp/gen" --large < "$tmp/row"
} | "$tmp/scan" > "$tmp/result"
diff -u b190_fl704_checks.txt "$tmp/result"
