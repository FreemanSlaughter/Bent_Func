#!/usr/bin/env bash
# From a fresh temporary directory, classify at 704 and verify the selected phase covers.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
cc=(g++ -std=c++17 -O3 -march=native -I"$src")
cd "$tmp"
# Only the DC coefficient in the affine equivalence test changes.
sed 's/704\*N/640*N/' "$src/equiv672.cpp" >equiv.cpp
"${cc[@]}" equiv.cpp -o equiv
python3 "$src/check_triples704.py" >classes
diff -u "$src/triples704_checks.txt" classes
cat classes
if [[ ${1:-} == classes ]]; then exit 0; fi
if [[ $# -eq 0 ]]; then
    mapfile -t cases < <(awk '{print $1}' "$src/phase_tri704_checks.txt")
    set -- "${cases[@]}"
    [[ $# == 38 ]]
fi
# The cuts are the same as at 688. Only the weight lower bound changes.
sed 's/weight=688/weight=704/' "$src/screen_tri688.cpp" >screen.cpp
"${cc[@]}" screen.cpp -o screen
"${cc[@]}" "$src/gen_tri688.cpp" -o gen
"${cc[@]}" "$src/gen_tri704.cpp" -o extended
"${cc[@]}" -shared -fPIC "$src/finish_t672.cpp" -o direct.so
"${cc[@]}" -shared -fPIC "$src/moment688.cpp" -o moment.so
python3 "$src/prepare_tri704.py" "$@"
for n; do
    input=gen$n.in
    case $n in
        17|18|29|30|31) run=(./gen 73) ;;
        24) run=(./gen 67) ;;
        58|60|63|65) run=(./gen 0) ;;
        67) run=(./gen 448) ;;
        40|46) run=(./extended 67); input=ag$n.in ;;
        54|57) run=(./extended 73 --shears); input=ag$n.in ;;
        55|56|66) run=(./extended 67 --shears); input=ag$n.in ;;
        *) run=(./gen -2) ;;
    esac
    "${run[@]}" <"$input" 2>counts | ./screen "h$n" >"left$n" 2>"stages$n"
    read -r label total spec pairs <"stages$n"
    [[ "$label" == stages && "$(tail -1 counts)" == "all cases $total" ]]
    [[ $(wc -l <"left$n") -eq $pairs ]]
    echo "Model $n $total $spec $pairs"
done
python3 "$src/check_phase_tri704.py" "$@" | tee retests
for n; do
    read -r label total spec pairs <"stages$n"
    read -r label id moments inc deriv vols < <(grep "^Retest $n " retests)
    [[ $label == Retest && $id == "$n" && $((moments+inc+deriv+vols)) -eq $pairs ]]
    grep -Fx "$n $total $spec $pairs $moments $inc $deriv $vols" "$src/phase_tri704_checks.txt"
done
