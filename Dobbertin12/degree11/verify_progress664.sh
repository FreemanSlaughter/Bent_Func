#!/usr/bin/env bash
# All new computations, beginning at the phase list of high656hi.md.
# To regenerate earlier inputs see progress664.md.
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
check_log() {
    local expected=$1
    shift
    "$@" | tee "$tmp/run"
    diff -u "$expected" "$tmp/run"
}
check_log finish656_checks.txt bash verify_finish656.sh
check_log 664_checks.txt bash verify_664.sh
for stage in 968 960 76end; do
    check_log "upper${stage}_checks.txt" python3 "check_upper${stage}.py"
done
check_log b580_checks.txt bash verify_b580.sh
check_log levelgap_checks.txt bash verify_levelgap.sh
echo 'All progress664 transcripts match.'
