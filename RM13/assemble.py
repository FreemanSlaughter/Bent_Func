"""Build the supplement from the same proof notes distributed in the archive."""
from pathlib import Path
import re

breaks = {
    "overview": [],
    "lower": [],
    "switch": ["## Three eleven-bit classes", "To separate these orbits"],
    "nearby": ["## Low-weight polynomials", "## The row argument", "For each nonzero row $j$"],
    "count": ["In all other cases", "## A lower bound without conjugacy calculations"],
    "words": [],
    "primitive": [],
    "mixed": ["## Ranks four through eight"],
    "high_rank": [],
    "rank_ten": ["Put $j=6-d$", "## Final bias"],
    "zero": ["## When $P$ vanishes", "Fix $x,y,z$"],
    "rank_full": ["## The two restrictions"],
    "negative": ["We use two observations on $Z$."],
}

sections = []
for name, prefixes in breaks.items():
    s = Path(name + ".md").read_text().strip()
    s = s.replace("\nFreeman Slaughter, University of South Florida, fslaughter@usf.edu\n", "")
    s = re.sub(r'\[([^\]]+)\]\([a-z_]+\.(?:txt|md|py)\)', r'**\1**', s)
    # Keep all digits of the long integer in the word count on the page.
    s = re.sub(r"(?m)^(\d{50})(\d{25,})$", r"\1\n\2", s)
    if name == "overview":
        s = "\n".join(line+" {.unnumbered}" if line.startswith("#") else line for line in s.splitlines())
        s += "\n\n" + r"\setcounter{tocdepth}{1}" + "\n" + r"\tableofcontents"
    for prefix in prefixes:
        first, last = s.split(prefix, 1)
        s = first.rstrip() + "\n\n" + r"\clearpage" + "\n\n" + prefix + last
    sections.append(s)
Path("build/notes.md").write_text("\n\n\\clearpage\n\n".join(sections) + "\n")
