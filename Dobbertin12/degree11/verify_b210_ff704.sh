#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 b210_ff704.cpp -o "$tmp/b210"
"$tmp/b210" < boundary704_models.txt | tee "$tmp/result"
diff -u b210_ff704_checks.txt "$tmp/result"
