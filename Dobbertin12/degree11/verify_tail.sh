#!/usr/bin/env bash
set -euo pipefail
unset PYTHONOPTIMIZE
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
b=$(mktemp -d)
trap 'rm -f "$b"/*; rmdir "$b"' EXIT
compile() {
    echo "Checking $1.cpp"
    g++ -std=c++17 -O3 -march=native "check_$1.cpp" -o "$b/$1"
}
compile gram8
"$b/gram8" > "$b/grams"
compile leaf8
"$b/leaf8" <gram8_inputs.txt > "$b/leaves"
echo "Checking gram8.py"
python3 check_gram8.py "$b/grams" "$b/leaves"
for name in balzero6 balzero9; do
    compile "$name"
    "$b/$name" | sed "s/ *$//"
done
compile uvline
echo "Checking uvline.py"
"$b/uvline" | python3 check_uvline.py
compile uvsix
"$b/uvsix" | tee "$b/sixrows" | sed "s/ *$//"
echo "Checking uvend.py"
python3 check_uvend.py < "$b/sixrows"
"$b/uvsix" 4 | sed "s/ *$//"
compile zu8
compile zu_gram
"$b/zu8" > "$b/zurows"
echo "Checking zu8.py"
python3 check_zu8.py "$b/zurows" "$b/zu_gram"
echo "Checking lowzu8.py"
python3 check_lowzu8.py
echo "Rank-eight follow-up calculations completed."
