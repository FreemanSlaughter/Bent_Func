#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 boundary_ff704.cpp -o "$tmp/boundary"
"$tmp/boundary" < boundary704_models.txt | tee "$tmp/result"
diff -u boundary_ff704_checks.txt "$tmp/result"
