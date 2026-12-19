set -e
export XDG_CACHE_HOME="$PWD/build/cache" TEXMFVAR="$PWD/build/tex"
mkdir -p build/cache build/tex
pandoc --from markdown --to latex --standalone --metadata-file=meta.yaml -N proofs.md -o build/proofs.tex
cd build
for i in 1 2; do xelatex -interaction=nonstopmode -halt-on-error proofs.tex > typeset.log || (tail -25 typeset.log; exit 1); done
grep -E 'Overfull|Missing character|Output written' typeset.log || true
cp proofs.pdf ../proofs.pdf
pdftotext -layout proofs.pdf output.txt
python - <<'PY'
for i,p in enumerate(open("output.txt").read().strip().split("\f")):
 lines=[s.strip() for s in p.splitlines() if s.strip()]
 print(i+1,len(lines),lines[1][:64],lines[-2][:80])
PY
