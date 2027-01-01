#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
cc=(g++ -std=c++17 -O3 -march=native)
"${cc[@]}" gen_t672.cpp -o "$work/gen"
"${cc[@]}" cuts_t672.cpp -o "$work/cuts"
"${cc[@]}" screen_t672.cpp -o "$work/screen"
"${cc[@]}" -shared -fPIC small_b672.cpp -o "$work/small.so"
cd "$work"
python3 "$src/prepare_t672.py" b24
python3 - <<'PY'
from pathlib import Path
p=Path('hb24')
lines=p.read_text().splitlines()
d,inc,_,_,n,k=map(int,lines[0].split())
assert d==10 and inc==10 and n==19
lines[0]=' '.join(map(str,[d,inc,298,240,n,k]))
p.write_text('\n'.join(lines)+'\n')
PY
./gen 768 <genb24.in | ./screen hb24 >leftb24 2>stats
cat stats
[[ $(cat stats) == "stages 4240295 3983748 2904729 14958" ]]
python3 "$src/check_b24_672.py"
