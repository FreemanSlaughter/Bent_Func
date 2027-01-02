#!/usr/bin/env bash
# Replay every quadratic and affine completion used in the extra comparisons.
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cc=(g++ -std=c++17 -O3 -march=native -mbmi2)
"${cc[@]}" -DGENERATORS cubictop704.cpp -o "$tmp/group"
"${cc[@]}" gen_fp704.cpp -o "$tmp/gen"
"${cc[@]}" b190_fl704.cpp -o "$tmp/weights"
while read -r tag stop target; do
    sed -n "$((1+${tag#b}))p" boundary704_models.txt | "$tmp/group" > "$tmp/row"
    read -r name mode d n rest < <(awk -v t="$tag" '$1==t' full704_runs.txt)
    args=()
    if [[ $mode != default ]]; then args+=("--$mode"); fi
    {
        awk '{for(i=1;i<=2+$2;i++)printf "%d ",$i;print ""}' "$tmp/row"
        "$tmp/gen" "${args[@]}" < "$tmp/row" 2> "$tmp/count"
    } | "$tmp/weights" "$stop" 2> "$tmp/n" | sed "s/^/$tag /" >> "$tmp/completions"
    [[ $(tail -1 "$tmp/count") == "all cases $n" && $(cat "$tmp/n") == "$n" ]]
done < more704_limits.txt
diff -u more704_completions.txt "$tmp/completions"
python3 check_more704.py | diff -u more704_checks.txt -
