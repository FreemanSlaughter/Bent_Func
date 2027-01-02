#!/usr/bin/env bash
# Compare pruned families with the original full moment matrices on small samples.
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cc=(g++ -O3 -std=c++17 -march=native -mbmi2)
"${cc[@]}" -DGENERATORS cubictop704.cpp -o "$tmp/group"
"${cc[@]}" gen_family712.cpp -o "$tmp/gen"
"${cc[@]}" -DAUDIT_RANK family712.cpp -o "$tmp/check"
{ cat lowodd712_tops.txt; tail -2 low712_models.txt; cat high712_models.txt net728_models.txt high728_models.txt; } | "$tmp/group" > "$tmp/maps"
index=0
while read -r tag mode k h rest;do
    ((++index))
    if [[ $k == 0 ]];then continue;fi
    sed -n "${index}p" "$tmp/maps" > "$tmp/row"
    # A low test cap limits the size of this audit independently of the real runs.
    { awk '{for(i=1;i<=2+$2;i++)printf "%d ",$i;print ""}' "$tmp/row"
      "$tmp/gen" "$k" --audit < "$tmp/row" 2>"$tmp/details"
    } | "$tmp/check" 148 "$mode" >/dev/null 2>"$tmp/report"
    grep -qx "tail $h" "$tmp/details"
    grep -q '^65 rows ' "$tmp/report"
    echo "$tag audited"
done < phase712_runs.txt
[[ $index == 83 ]]
