set -eu
export XDG_CACHE_HOME="$PWD/build/cache" TEXMFVAR="$PWD/build/tex"
mkdir -p build/cache build/tex
python3 -B assemble.py
pandoc --from markdown --to latex --standalone --metadata-file=meta.yaml -N build/notes.md -o build/followup.tex
cd build
for i in 1 2; do xelatex -interaction=nonstopmode -halt-on-error followup.tex > typeset.log || (tail -30 typeset.log; exit 1); done
grep -E 'Overfull|Missing character|Output written' typeset.log || true
cp followup.pdf ../followup.pdf
