#!/usr/bin/env bash
# Usage: bash verify_full704.sh [quick|phases [tag ...]]
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [[ ${1:-} != phases ]]; then
    python3 check_full704.py | diff -u full704_inputs.txt -
    python3 summarize_full704.py | diff -u full704_bounds.txt -
    bash verify_fl704.sh
    if [[ ${1:-} == quick ]]; then exit; fi
    python3 uniform_fl704.py | diff -u uniform_fl704_checks.txt -
    bash verify_more704.sh
    for check in fp704 h80_ff704 boundary_ff704 b210_ff704 b210_fp704 b190_fl704; do
        bash "verify_$check.sh"
    done
else
    shift
fi
cc=(g++ -std=c++17 -O3 -march=native -mbmi2)
"${cc[@]}" -DGENERATORS cubictop704.cpp -o "$tmp/group"
"${cc[@]}" gen_fp704.cpp -o "$tmp/gen"
"${cc[@]}" screen_full704.cpp -o "$tmp/screen"
"${cc[@]}" dual_fl704.cpp -o "$tmp/dual"
awk '$1==11' boundary704_models.txt high704_models.txt | "$tmp/group" > "$tmp/maps"
[[ $(wc -l < "$tmp/maps") == 29 ]]
if (( $# == 0 )); then
    mapfile -t tags < <(awk '{print $1}' full704_runs.txt)
else
    tags=("$@")
fi
for tag in "${tags[@]}"; do
    # b323 reuses the b190 cover by a verified permutation.
    [[ $tag != b323 ]] || tag=b190
    index=$(awk -v tag="$tag" '$1==tag{print NR}' full704_inputs.txt)
    [[ $index =~ ^[1-9][0-9]*$ ]]
    read -r name mode d n first second maxd < <(awk -v t="$tag" '$1==t' full704_runs.txt)
    args=()
    if [[ $mode != default ]]; then args+=("--$mode"); fi
    sed -n "${index}p" "$tmp/maps" > "$tmp/row"
    awk '{for(i=1;i<=2+$2;i++)printf "%d ",$i;print ""}' "$tmp/row" > "$tmp/top"
    {
        cat "$tmp/top"
        "$tmp/gen" "${args[@]}" < "$tmp/row" 2> "$tmp/count"
    } | "$tmp/screen" "$d" > "$tmp/live" 2> "$tmp/screenlog"
    [[ $(tail -1 "$tmp/count") == "all cases $n" ]]
    read -r word total slow kept < "$tmp/screenlog"
    [[ $word == screen && $total == "$n" && $kept == "$first" ]]
    if [[ $tag == b279 ]]; then
        python3 -c 'from check_fl704 import PHASES
import sys
assert sorted(int(line.split()[0]) for line in sys.stdin)==sorted(PHASES)' < "$tmp/live"
    fi
    cat "$tmp/top" "$tmp/live" | "$tmp/dual" "$d" > "$tmp/final" 2> "$tmp/log"
    read -r word total kept tightened < "$tmp/log"
    [[ $word == dual && $total == "$first" && $kept == "$second" ]]
    actual=$(awk 'BEGIN{x=0} $4>x{x=$4} END{print (x ? x : "-")}' "$tmp/final")
    [[ $actual == "$maxd" ]]
    echo "$tag $mode $d $total masks after first test of $n, $kept after dual, D max $actual"
done
