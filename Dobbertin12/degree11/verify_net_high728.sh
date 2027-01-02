#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
g++ -std=c++17 -O3 -march=native net_high728.cpp -o "$tmp/net"
"$tmp/net" < net728_models.txt | python3 net_high728.py > "$tmp/checks"
diff -u net_high728_checks.txt "$tmp/checks"
