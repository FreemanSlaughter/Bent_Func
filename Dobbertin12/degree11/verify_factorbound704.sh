#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
sed 's/144<=w\&\&w<=208/128<=w\&\&w<=224/' coupled704.cpp > "$tmp/ranks.cpp"
g++ -std=c++17 -O3 "$tmp/ranks.cpp" -o "$tmp/ranks"
python3 check_factorbound704.py "$tmp/ranks" | tee "$tmp/report"
diff -u factorbound704_checks.txt "$tmp/report"
