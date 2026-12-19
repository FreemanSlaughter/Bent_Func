#!/bin/sh
# Optional. Writes only to a fresh directory under build/.
set -eu
cd "$(dirname "$0")"
unset PYTHONOPTIMIZE
mkdir -p build
d=$(mktemp -d build/regenerate.XXXXXX)
echo "Writing generated certificates in $d"
mkdir "$d/four" "$d/odd"
cp sections/four/generate.py sections/four/two.py "$d/four/"
cp sections/odd/generate.py sections/odd/odd.py "$d/odd/"
(cd "$d/four" && python3 -B generate.py dual36.json && python3 -B two.py)
(cd "$d/odd" && python3 -B generate.py > generation.txt && python3 -B odd.py)
cmp sections/four/dual36.json "$d/four/dual36.json"
cmp sections/odd/separators.txt "$d/odd/separators.txt"
echo 'Both generated files match the stored certificates.'
