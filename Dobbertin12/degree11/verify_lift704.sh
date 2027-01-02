#!/usr/bin/env bash
# Verify stored Boolean functions. Pass search to also reproduce both searches.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
python3 check_lift704.py verify | tee "$tmp/checks"
diff -u lift704_checks.txt "$tmp/checks"
if [[ ${1:-} == search ]]; then
    g++ -O3 -std=c++17 search_full704.cpp -o "$tmp/project"
    g++ -O3 -std=c++17 lift_full704.cpp -o "$tmp/lift"
    python3 check_lift704.py prepare | "$tmp/project" > "$tmp/output"
    diff -u search_full704_checks.txt "$tmp/output"
    python3 check_lift704.py switch | "$tmp/lift" > "$tmp/certs"
    diff -u lift704_words.txt "$tmp/certs"
fi
