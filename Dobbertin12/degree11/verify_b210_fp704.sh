#!/usr/bin/env bash
# Replay the phase cover and the additional b210 checks.
set -euo pipefail
cd "$(dirname "$0")"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
unset PYTHONOPTIMIZE
cc=(g++ -std=c++17 -O3 -march=native)
"${cc[@]}" -DGENERATORS cubictop704.cpp -o "$tmp/group"
"${cc[@]}" gen_fp704.cpp -o "$tmp/gen"
"${cc[@]}" screen_full704.cpp -o "$tmp/screen"
"${cc[@]}" weights_b210_fp704.cpp -o "$tmp/weights"
sed -n '211p' boundary704_models.txt | "$tmp/group" >"$tmp/maps"
{
    awk '{for(i=1;i<=2+$2;i++)printf "%d ",$i;print ""}' "$tmp/maps"
    "$tmp/gen" <"$tmp/maps" 2>"$tmp/cover" | tee "$tmp/masks"
} | "$tmp/screen" 338 >"$tmp/live" 2>"$tmp/stages"
{
    tail -1 "$tmp/cover"
    cat "$tmp/stages"
    python3 check_b210_fp704.py "$tmp/maps" "$tmp/live"
    "$tmp/weights" <"$tmp/masks"
} | tee "$tmp/out"
diff -u b210_fp704_checks.txt "$tmp/out"
