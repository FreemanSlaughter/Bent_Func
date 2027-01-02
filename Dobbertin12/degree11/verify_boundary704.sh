#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
g++ -O3 -std=c++17 boundary704.cpp -o "$tmp/enumerate"
sed 's/704\*N/640*N/' equiv672.cpp >"$tmp/equiv.cpp"
g++ -O3 -std=c++17 "$tmp/equiv.cpp" -o "$tmp/equiv"
cd "$tmp"
python3 "$src/check_boundary704.py" | ./enumerate 2>counts | ./equiv >models
diff -u "$src/boundary704_checks.txt" counts
diff -u "$src/boundary704_models.txt" models
PYTHONPATH="$src" python3 - <<'PY'
from collections import Counter
from check_high640 import np, wh, rank
counts=Counter()
for row in open('models'):
    d,*masks=map(int,row.split())
    x=np.arange(1<<d)
    f=sum(((x&a)==a).astype(int) for a in masks)%2
    w=wh(1-2*f)*(2048>>d)
    assert w[0]==640 and rank(list(map(int,np.flatnonzero(w))))==d
    peak=int(max(abs(w[1:])))
    assert peak in (384,320)
    counts[(1408-peak)//4,d]+=1
assert counts=={(256,6):2,(256,7):10,(256,8):67,(256,9):135,(256,10):96,
                (256,11):25,(272,9):18,(272,10):13,(272,11):2}
print('boundary census',sorted(counts.items()))
PY
g++ -O3 -std=c++17 "$src/cubictop704.cpp" -o cubictop
python3 "$src/cubictop704.py" models >tops
test "$(awk '$1==$2 { n++ } END { print n }' tops)" -eq 197
