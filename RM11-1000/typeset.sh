#!/bin/sh
set -eu
cd "$(dirname "$0")"
export XDG_CACHE_HOME="$PWD/build/cache" TEXMFVAR="$PWD/build/tex"
mkdir -p build/cache build/tex
for i in 1 2; do
    xelatex -interaction=nonstopmode -halt-on-error -output-directory=build radius.tex > build/radius.outlog || { tail -35 build/radius.outlog; exit 1; }
done
grep -E 'Overfull|Missing character|Output written' build/radius.outlog || true
cp build/radius.pdf .
