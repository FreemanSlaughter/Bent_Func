#!/usr/bin/env bash
# Reproduce the finite steps of progress592.md. No solver required.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
compile() {
  g++ -O3 -march=native -std=c++17 "$1.cpp" -o "$tmp/$1"
}
echo "Degree nine, weight 592"
python3 check_nine632.py
compile check_phase576
g++ -O3 -march=native -std=c++17 -fPIC -shared phase576bounds.cpp -o "$tmp/bounds.so"
python3 check_factor592.py "$tmp/bounds.so"
python3 check_triples592.py "$tmp/check_phase576"
echo "Degree eleven, weight 560, rank-two variation"
python3 check_rank2low560.py
compile check_b2switch
python3 check_b2masks.py | "$tmp/check_b2switch"
compile check_b2scan
"$tmp/check_b2scan"
python3 check_b2dual.py
echo "Degree eleven, weight 560, rank-eight variation"
python3 check_bias8flat.py
compile check_bias8half
"$tmp/check_bias8half"
python3 check_b8prices.py
for name in check_b8pure check_bias8positive check_bias8zero; do
  compile "$name"
  "$tmp/$name"
done
echo "Degree eleven, rank-eight variation at u=256, W=0"
compile check_bias8constant
"$tmp/check_bias8constant"
python3 check_b8local.py
