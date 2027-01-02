#!/usr/bin/env bash
# Reproduce the calculations at auxiliary weight 580 with a varying radical.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo 'Classification at weight 580 (vary580.md)'
python3 check_vary580.py
compile check_spaces580
python3 check_vary580.py tables | "$tmp/check_spaces580" | tee "$tmp/spaces580.out"
python3 check_vary580.py compare < "$tmp/spaces580.out"
echo 'Negative control: a corrupted row must be rejected'
if sed 's/rank 8 N 2344 spaces 1705 sign matches 7920 bent 0/rank 8 N 2344 spaces 1705 sign matches 7920 bent 1/' \
     "$tmp/spaces580.out" | python3 check_vary580.py compare >/dev/null 2>&1; then
  echo 'corrupted row accepted'; exit 1
else
  echo 'corrupted row rejected'
fi
echo
echo 'Balanced parity at weight 580 (balanced580.md, balanced580b.md)'
python3 check_balanced580.py
compile check_moments580
"$tmp/check_moments580"
compile check_sections580
"$tmp/check_sections580" A | grep -v '^config'
"$tmp/check_sections580" B | tee "$tmp/sectionsB.out" | grep -v '^config'
grep '^config' "$tmp/sectionsB.out" > "$tmp/configs.out"
python3 check_balanced580.py configurations | diff - "$tmp/configs.out"
echo "The $(wc -l < "$tmp/configs.out") configurations of class B printed by the program are the stored ones"
echo 'Negative control: a certificate with one multiplier removed must be rejected'
python3 - <<'PY'
import json
import check_balanced580 as c
from check_bal10 import verify
stored = json.loads(c.STORE.read_text())
c.LINES[:] = stored['configurations']
bad = 0
for cls in c.CLASSES:
    for t in range(4):
        for (name, data, limit), (den, terms) in zip(c.trials(cls, t), stored[cls][t]):
            big = max(range(len(terms)), key=lambda k: terms[k][1])
            bad += verify(data, [den, terms[:big]+terms[big+1:]]) >= den*limit
print('rejected', bad, 'of', sum(len(x) for cls in c.CLASSES for x in stored[cls]), 'weakened certificates')
assert bad >= 400
PY
echo
echo 'Setup for biased parity at weight 580 (biased580.md). The comparison is open.'
python3 check_biased580.py
