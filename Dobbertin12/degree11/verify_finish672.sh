#!/usr/bin/env bash
# New checks for the twenty classes in progress672.md.
set -euo pipefail
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
case ${1:-all} in
    all|pencils|boundary|b24|ledger) ;;
    *) echo "usage: bash verify_finish672.sh [pencils|boundary|b24|ledger]" >&2; exit 2 ;;
esac
python3 coverage_672.py
if [[ ${1:-all} == all || ${1:-all} == pencils ]]; then
    bash verify_p672ten.sh
    bash verify_p11_672.sh
fi
if [[ ${1:-all} == all || ${1:-all} == boundary ]]; then
    bash verify_b21_672.sh
    bash verify_mixed_b672.sh
fi
if [[ ${1:-all} == all || ${1:-all} == b24 ]]; then
    bash verify_b24_672.sh
    bash verify_coupled_b24_672.sh
    bash verify_edge_b24_672.sh
    bash verify_b24pair672.sh
    bash verify_b24_joint672.sh
fi
