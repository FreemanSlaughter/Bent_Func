#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 h80_ff704.cpp -o "$tmp/h80"
"$tmp/h80" < high704_models.txt | tee "$tmp/result"
diff -u h80_ff704_checks.txt "$tmp/result"
