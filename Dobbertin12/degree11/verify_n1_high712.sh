#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
python3 - <<'PY'
from check_full704 import X, gram
from pathlib import Path
m=[259,268,515,560,1027,1029,1216]
assert list(map(int,Path('low712_models.txt').read_text().splitlines()[13].split()))==[11]+m
z=sum(((X&a)==a).astype(int) for a in m)
assert (z&1).sum()==712 and gram(z&1,z>>1&1)[:3]==(8,10,12)
PY
g++ -std=c++17 -O3 -march=native n1_high712.cpp -o "$tmp/n1"
"$tmp/n1" > "$tmp/checks"
diff -u n1_high712_checks.txt "$tmp/checks"
