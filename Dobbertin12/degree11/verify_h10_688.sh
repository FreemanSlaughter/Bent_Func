#!/usr/bin/env bash
# Supply 10, 11 and/or 12 as arguments to select models.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
flags=(-march=native -O3 -std=c++17 -I"$src")
# Select the flag for models 10 and 11. Fill each lookup table by doubling.
sed -e 's/bool proj=(flag==-2.*;order\[!proj\]/bool proj=flag==15 ? (i>=6 || j>=4) : (i<7);order[!proj]/' \
    -e 's/for(int b=1;b<512;b++){/for(int b=1;b<512;b<<=1){/' \
    -e 's/z\[b\]=z\[b\&(b-1)\]\^u;/for(int l=0;l<b;l++)z[l+b]=z[l]^u;/' \
    gen_t672.cpp >"$tmp/gen.cpp"
sed -e 's/weight=696/weight=688/' -e 's/assert(nc==13\&\&dim==11);//' \
    screen_boundary680.cpp >"$tmp/screen.cpp"
g++ "${flags[@]}" cuts_t672.cpp -o "$tmp/cuts"
g++ "${flags[@]}" flats_h10_688.cpp -o "$tmp/flats"
g++ "${flags[@]}" "$tmp/gen.cpp" -o "$tmp/gen"
g++ "${flags[@]}" "$tmp/screen.cpp" -o "$tmp/screen"
g++ "${flags[@]}" -fPIC -shared moment688.cpp -o "$tmp/moment.so"
cd "$tmp"
if [[ $# -eq 0 ]]; then set -- 10 11 12; fi
python3 "$src/prepare_h10_688.py" "$@"
for i; do
    : >"left$i"
    if [[ "$i" == 12 ]]; then
        ./gen 896 <"genn$i.in" 2>counts | ./screen "hn$i" >"left$i" 2>stats
        echo "$i all $(cat stats)"
    else
        for mode in unused coupled; do
            ./gen 15 "--$mode" <"genn$i.in" 2>counts | ./screen "hn$i" >>"left$i" 2>stats
            echo "$i $mode $(cat stats)"
        done
    fi
    python3 "$src/check_h10_688.py" "$i"
done | tee results
for i; do grep "^$i " "$src/h10_688_checks.txt"; done >expected
diff -u expected results
