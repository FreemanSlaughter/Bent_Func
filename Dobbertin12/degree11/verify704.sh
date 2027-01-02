#!/usr/bin/env bash
# Full replay, including the large phase covers. Pass quick to check stored records only.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
python3 check_coverage704.py
bash verify_lift704.sh
if [[ ${1:-} == quick ]]; then bash verify_full704.sh quick; exit; fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
for step in class pencil boundary high period rank; do
    bash "verify_${step}704.sh"
done
g++ -O3 -std=c++17 flat704.cpp -o "$tmp/flat"
"$tmp/flat"
for step in exceptional common even tri; do
    bash "verify_${step}704.sh"
done
bash verify_ten704.sh
bash verify_full704.sh
