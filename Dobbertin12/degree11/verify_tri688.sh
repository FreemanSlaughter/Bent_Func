#!/usr/bin/env bash
# With no arguments, verify the classification, transfers and every new phase cover.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cc=(g++ -std=c++17 -O3 -march=native)
cd "$tmp"
python3 "$src/check_triples688.py" >classes
diff -u "$src/triples688_checks.txt" classes
cat classes
"${cc[@]}" "$src/cuts_t672.cpp" -o cuts
python3 "$src/transfer_tri688.py"
if [[ ${1:-} == classes ]]; then exit 0; fi
if [[ $# -eq 0 ]]; then set -- 0 1 2 5 6 7 8 9 10 11 12 13 14; fi
"${cc[@]}" "$src/gen_tri688.cpp" -o gen
"${cc[@]}" "$src/gen_t672.cpp" -o old
"${cc[@]}" "$src/screen_tri688.cpp" -o screen
"${cc[@]}" -shared -fPIC "$src/finish_t672.cpp" -o direct.so
"${cc[@]}" -shared -fPIC "$src/moment688.cpp" -o moment.so
python3 "$src/prepare_tri688.py" "$@"
for n; do
    case $n in
        0|2|5|11) run=(./gen -2) ;;
        1|7) run=(./gen 67) ;;
        6) run=(./old 67) ;;
        8) run=(./gen 67 --shifts) ;;
        9|10) run=(./gen 71) ;;
        12) run=(./gen 65) ;;
        13|14) run=(./gen 448) ;;
        *) echo 'Choose one of the 13 new phase comparisons or classes.' >&2; exit 1 ;;
    esac
    "${run[@]}" <"gen$n.in" 2>counts | ./screen "h$n" >"left$n" 2>"stages$n"
    read -r label total spec pairs <"stages$n"
    [[ "$label" == stages && "$(tail -1 counts)" == "all cases $total" ]]
    [[ $(wc -l <"left$n") -eq $pairs ]]
    echo "Model $n $total $spec $pairs"
done
python3 "$src/check_phase_tri688.py" "$@" | tee retests
for n; do
    read -r label total spec pairs <"stages$n"
    read -r label id moments incidence derivative < <(grep "^Retest $n " retests)
    [[ $label == Retest && $id == "$n" && $((moments+incidence+derivative)) -eq $pairs ]]
    grep -Fx "$n $total $spec $pairs $moments $incidence $derivative" "$src/phase_tri688_checks.txt"
done
