#!/usr/bin/env bash
# bash verify_phase712.sh [quick | phases [e0 n1 ...]]
set -euo pipefail
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
if [[ ${1:-} == phases ]]; then
    shift
else
    python3 check_upper712.py | diff -u upper712_checks.txt -
    python3 check_phase712.py | diff -u phase712_bounds.txt -
    diff -u <(cut -d' ' -f1 phase712_bounds.txt) <(cut -d' ' -f1 phase712_runs.txt)
    awk '$9!=0 || ($2=="plain" || $2=="symmetric") && $5*2^$4!=$6 {exit 1}' phase712_runs.txt
    if [[ ${1:-} == quick ]]; then echo 'Bounds verified'; exit; fi
    for check in low712 high712 n1_high712 lowodd712 net728 high728 net_high728 fibres_high728 flatodd712; do
        bash "verify_$check.sh"
    done
fi
cc=(g++ -std=c++17 -O3 -march=native -mbmi2)
"${cc[@]}" -DGENERATORS cubictop704.cpp -o "$tmp/group"
for file in gen_fp704 gen_family712 family712 screen_full704;do
    "${cc[@]}" "$file.cpp" -o "$tmp/$file"
done
{ cat lowodd712_tops.txt;tail -2 low712_models.txt;cat high712_models.txt net728_models.txt high728_models.txt; } | "$tmp/group" > "$tmp/maps"
[[ $(wc -l < "$tmp/maps") == 83 ]]
if (( $# == 0 ));then
    mapfile -t tags < <(cut -d' ' -f1 phase712_runs.txt)
else
    tags=("$@")
fi
for tag in "${tags[@]}";do
    index=$(awk -v t="$tag" '$1==t{print NR}' phase712_bounds.txt)
    [[ $index =~ ^[1-9][0-9]*$ ]]
    read -r name _ _ _ _ d _ _ cap _ < <(sed -n "${index}p" phase712_bounds.txt)
    read -r model mode k h rows mass n slow kept < <(awk -v t="$tag" '$1==t' phase712_runs.txt)
    [[ $name == "$model" && $kept == 0 ]]
    sed -n "${index}p" "$tmp/maps" > "$tmp/row"
    awk '{for(i=1;i<=2+$2;i++)printf "%d ",$i;print ""}' "$tmp/row" > "$tmp/top"
    generate(){
        if [[ $mode == large || $mode == quick ]];then
            "$tmp/gen_fp704" "--$mode" < "$tmp/row" 2> "$tmp/count"
        else
            { cat "$tmp/top"; "$tmp/gen_family712" "$k" < "$tmp/row" 2> "$tmp/count"; } |
                "$tmp/family712" "$cap" "$mode" 2> "$tmp/batch"
        fi
    }
    if (( n ));then
        { cat "$tmp/top"; generate; } | "$tmp/screen_full704" "$d" > "$tmp/live" 2> "$tmp/screen"
        [[ $(tail -1 "$tmp/screen") == "screen $n $slow 0" ]]
    else
        generate > "$tmp/live"
    fi
    [[ ! -s "$tmp/live" ]]
    if [[ $mode == large || $mode == quick ]];then
        [[ $(tail -1 "$tmp/count") == "all cases $n" && $n == "$mass" ]]
    else
        grep -qx "tail $h" "$tmp/count"
        [[ $(tail -1 "$tmp/count") == "prefixes $rows" && $((rows<<h)) == "$mass" ]]
        grep -qx "$rows rows $mass masks $n left" "$tmp/batch"
    fi
    echo "$tag D >= $d, $mass represented, $n individual checks, 0 remaining"
done
