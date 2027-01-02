#!/usr/bin/env bash
# Cubic-part exclusions for arbitrary lower terms. See top680.md.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cd "$tmp"
mode=${1:-all}
case "$mode" in all|joint|triples|net|boundary) ;; *) exit 2;; esac
cc=(g++ -std=c++17 -O3 -march=native)
"${cc[@]}" "$src/joint_top680.cpp" -o joint
if [[ "$mode" != joint ]]; then
    "${cc[@]}" "$src/top680.cpp" -o screen
    if [[ "$mode" != triples ]]; then
        "${cc[@]}" "$src/gen_t672.cpp" -o gen
    fi
    if [[ "$mode" == all || "$mode" == triples ]]; then
        "${cc[@]}" "$src/gen680.cpp" -o cross
        python3 "$src/check_680.py"
    fi
fi
for i in 0 1 2 3 n a; do
    case "$i" in
        n) part=net; expected='4472472 22409 304 624';;
        a) part=boundary; expected='60313463 69872 6834 615';;
        0) part=triples; expected='66840 141 22 615';;
        1) part=triples; expected='2215742 204 61 615';;
        2) part=triples; expected='11746768 289 108 615';;
        3) part=triples; expected='6429676 65 38 587';;
    esac
    [[ "$mode" == all || "$mode" == joint || "$mode" == "$part" ]] || continue
    sed -n "s/^$i //p" "$src/top680_checks.txt" >test
    [[ -s test ]]
    case "$i" in a) [[ $(wc -l <test) == 250 ]];; *) read -r total pass groups cap <<<"$expected"; [[ $(wc -l <test) == "$groups" ]];; esac
    if [[ "$mode" != joint ]]; then
        case "$part" in
            triples)
                ./cross "$i" 2>gen.log | ./screen "h$i" 712 >actual 2>stats;;
            net)
                python3 "$src/prepare_net696.py"
                ./gen 7 <genn.in | ./screen hn 712 >actual 2>stats;;
            boundary)
                "${cc[@]}" "$src/cuts_t672.cpp" -o cuts
                "${cc[@]}" "$src/bound_boundary680.cpp" -o select
                python3 "$src/phase_boundary680.py"
                ./gen 545 <gena.in | ./screen ha 712 2>stats | ./select >actual;;
        esac
        cat stats
        [[ $(cat stats) == "$expected" ]]
        diff -u test actual
    fi
    ./joint "$i" <test
done
if [[ "$mode" != triples && "$mode" != boundary ]]; then
    python3 "$src/check_net_low_high680.py"
fi
