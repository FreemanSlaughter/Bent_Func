#!/bin/sh
set -eu
cd "$(dirname "$0")"
export XDG_CACHE_HOME="$PWD/build/cache" TEXMFVAR="$PWD/build/tex"
mkdir -p build/cache build/tex
python3 -B assemble.py
pandoc --from markdown --to latex --standalone --metadata-file=meta.yaml -N build/notes.md -o build/supplement.tex
cd build
for i in 1 2; do xelatex -interaction=nonstopmode -halt-on-error supplement.tex > typeset.log || (tail -30 typeset.log; exit 1); done
grep -E 'Overfull|Missing character|Output written' typeset.log || true
cp supplement.pdf ../supplement.pdf
