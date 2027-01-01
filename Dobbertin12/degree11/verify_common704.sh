#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
unset PYTHONOPTIMIZE
python3 check_common704.py > "$tmp/checks"
g++ -std=c++17 -O3 coupled704.cpp -o "$tmp/coupled"
python3 check_coupled704.py "$tmp/coupled" >> "$tmp/checks"
cat "$tmp/checks"
diff -u common704_checks.txt "$tmp/checks"
