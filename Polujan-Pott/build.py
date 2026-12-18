"""Compile the five articles and overview, then add bookmarks and guide links."""
from pathlib import Path
import shutil
import subprocess
from tempfile import TemporaryDirectory

import pymupdf as pdf


ROOT = Path(__file__).resolve().parent
NOTES = [
    ("overview", "Overview", "", 1),
    ("ten-input/ten", "I. The ten-input construction", "The ten-input construction", 5),
    ("quadratic-dimensions", "II. Quadratic pairs and their dimensions", "Exact dimensions for pairs", 9),
    ("vectorial-equality", "III. Extremal vectorial bent functions", "Normal forms at", 6),
    ("affine-fibers", "IV. Affine permutations of the input fibers", "Restrictions on permutations", 5),
    ("boolean/boolean-classes", "V. Boolean counterexamples and EA classes", "Boolean counterexamples and their", 6),
]


def compile_note(source, folder):
    for _ in range(2):
        run = subprocess.run(["pdflatex", "-halt-on-error", "-interaction=nonstopmode",
                              f"-output-directory={folder}", source + ".tex"],
                             cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        if run.returncode:
            print(run.stdout.decode(errors="replace"))
            run.check_returncode()
    name = ROOT / (source + ".pdf")
    shutil.copyfile(Path(folder) / name.name, name)
    return name


def build():
    book = pdf.open()
    toc = []
    with TemporaryDirectory() as tmp:
        for source, title, _, expected in NOTES:
            path = compile_note(source, tmp)
            with pdf.open(path) as doc:
                if len(doc) != expected:
                    raise ValueError(f"Update page ranges in overview.tex for {source}")
                toc.append([1, title, len(book) + 1])
                book.insert_pdf(doc)
    book.set_toc(toc)
    book.set_metadata({"title": "The two problems of Polujan and Pott",
                       "author": "Freeman Slaughter",
                       "subject": "Bent functions and translation designs"})
    cover = book[0]
    for (_, _, anchor, _), (_, _, target) in zip(NOTES[1:], toc[1:]):
        (rect,) = cover.search_for(anchor)
        row = pdf.Rect(66, rect.y0 - 1, cover.rect.width - 66, rect.y1 + 1)
        cover.insert_link({"kind": pdf.LINK_GOTO, "from": row,
                           "page": target - 1, "to": pdf.Point(0, 0)})
    out = ROOT / "Polujan-Pott.pdf"
    book.save(out, garbage=4, deflate=True)
    book.close()
    with pdf.open(out) as check:
        links = [v["page"] + 1 for v in check[0].get_links() if v["kind"] == pdf.LINK_GOTO]
        if links != [item[2] for item in toc[1:]] or check.get_toc() != toc:
            raise ValueError("Check the PDF navigation")
        print(f"{out.name} has {len(check)} pages and {len(links)} guide links.")


if __name__ == "__main__":
    build()
