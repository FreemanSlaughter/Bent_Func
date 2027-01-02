#!/usr/bin/env bash
# Pass individual IDs to select one or more rows, e.g. bash verify_b688.sh 30
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
flags=(-march=native -O3 -std=c++17 -I"$src")
sed -e '1i#include <immintrin.h>' \
    -e '/ auto red=\[/i\ if(dim==11 \&\& flag==1539)stable_sort(order[1].begin(),order[1].end(),[\&](int i,int j){return ((flag>>e[i])\&(flag>>h[i])\&1)<((flag>>e[j])\&(flag>>h[j])\&1);});' \
    -e '/vector<char> seen(1<<n\[1\]);/i\   if(dim==11 \&\& flag==1539){\n   #include "fastgen_b688.hpp"\n   continue;\n   }' \
    -e '/vector<char> seen(1<<n\[1\]);/i\   if(dim==11 \&\& flag==7){\n   #include "splitb688.hpp"\n   continue;\n   }' gen_t672.cpp >"$tmp/gen.cpp"
# Bypass the incidence comparison on b24 and b25 for the bound on all lower terms.
sed -e 's/weight=696/weight=688/' -e 's/assert(nc==13\&\&dim==11);//' \
    -e 's/if(mx<=b\&\&sum<=inc\*b)/if(argc==3 || (mx<=b\&\&sum<=inc*b))/' screen_boundary680.cpp >"$tmp/screen.cpp"
g++ "${flags[@]}" gen_tri688.cpp -o "$tmp/tri"
g++ "${flags[@]}" quick_d10_688.cpp -o "$tmp/d10"
g++ "${flags[@]}" quick_b688.cpp -o "$tmp/quick"
g++ "${flags[@]}" cuts_t672.cpp -o "$tmp/cuts"
g++ "${flags[@]}" "$tmp/gen.cpp" -o "$tmp/gen"
g++ "${flags[@]}" "$tmp/screen.cpp" -o "$tmp/screen"
g++ "${flags[@]}" -fPIC -shared moment688.cpp -o "$tmp/moment.so"
g++ "${flags[@]}" -fPIC -shared finish_t672.cpp -o "$tmp/direct.so"
cd "$tmp"
if [[ $# -eq 0 ]]; then set -- $(awk 'NR>1{print $1}' "$src/b688_checks.txt"); fi
python3 "$src/prepare_b688.py" "$@"
for j; do
  read -r id flag mode n w inc pairs rest < <(awk -v j="$j" '$1==j' "$src/b688_checks.txt")
  extra=()
  if [[ "$j" == 24 || "$j" == 25 ]]; then extra=(--top); fi
  screen=(./screen "hb$j" "${extra[@]}")
  if [[ "$mode" == 3 ]];then screen=(./d10 "hb$j" "$(cat "outside$j")");fi
  if [[ "$mode" == 2 ]];then screen=(./quick "hb$j" "$(cat "outside$j")");fi
  gen=./gen
  case $j in 7|8|22|23) gen=./tri ;; esac
  "$gen" "$flag" <"genb$j.in" 2>counts | "${screen[@]}" >"leftb$j" 2>stats
  echo "$id $(tail -1 stats)"
  [[ $(tail -1 counts) == "all cases $n" ]]
  [[ $(tail -1 stats) == "stages $n $w $inc $pairs" ]]
  [[ $(wc -l <"leftb$j") == "$pairs" ]]
done
python3 "$src/top_b688.py"
python3 "$src/post_b688.py" "$@"
