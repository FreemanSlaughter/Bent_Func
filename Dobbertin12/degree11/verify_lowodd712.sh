#!/usr/bin/env bash
# Simultaneous classification for w = 712,728,...,952.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1
unset PYTHONOPTIMIZE
sed -e 's/assert(W\[0\]\*2048==704\*N);/assert(d==11 \&\& W[0]>=144 \&\& W[0]<=624 \&\& W[0]%32==16);/' -e 's/if(v.match(t))/if(v.W[0]==t.W[0]\&\&v.match(t))/' equiv672.cpp > "$tmp/equiv.cpp"
g++ -O3 -std=c++17 "$tmp/equiv.cpp" -o "$tmp/equiv"
g++ -O3 -std=c++17 cubictop704.cpp -o "$tmp/cubictop"
g++ -O3 -std=c++17 lowodd712.cpp -o "$tmp/generate"
cd "$tmp"
python3 "$src/check_lowodd712.py" | tee checks
for kind in tops alltops models triples checks; do
    diff -u "$src/lowodd712_$kind.txt" "$kind"
done
diff -u "$src/lowodd712_index.txt" idx
