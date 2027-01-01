#!/usr/bin/env bash
# Phase tests for boundary 22 and the coupled branch of 23.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
cc=(g++ -std=c++17 -O3 -march=native)
"${cc[@]}" cuts_t672.cpp -o "$tmp/cuts"
"${cc[@]}" screen_t672.cpp -o "$tmp/screen"
"${cc[@]}" -shared -fPIC tight_b672.cpp -o "$tmp/small.so"
cd "$tmp"
if [[ $# -eq 0 ]]; then set -- b22 b23; fi
for id; do
 case "$id" in
   b22)
     "${cc[@]}" "$src/gen_b22_672.cpp" -o gen
     python3 "$src/prepare_t672.py" b22
     options=(779)
     expected='stages 1123777 1002345 858650 1430'
     ;;
   b23)
     "${cc[@]}" "$src/gen_t672.cpp" -o gen
     python3 "$src/prepare_t672.py" b23u
     for p in genb23u.in cb23u hb23u; do mv "$p" "${p/u/}"; done
     options=(257 --coupled)
     expected='stages 2602071 2601708 2596060 13933'
     ;;
   *) exit 1 ;;
 esac
 ./gen "${options[@]}" <"gen$id.in" | ./screen "h$id" >"left$id" 2>stats
 cat stats
 [[ $(cat stats) == "$expected" ]]
 python3 "$src/check_mixed_b672.py" "$id"
 if [[ $id == b23 ]]; then python3 "$src/check_tight_b672.py"; fi
done
