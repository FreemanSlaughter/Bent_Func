"""Check the main paper's constants and witness encoding.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from pathlib import Path
import re
import lower
import count


def main():
    if not __debug__:
        raise SystemExit("Enable assertions for verification.")
    assert lower.SEEDS == count.SEEDS
    assert len(lower.SEEDS) == 2
    for v in range(-92, 93, 4):
        if v % 8 == 0:
            assert abs(v) <= 88
        else:
            z = v if (v-4)//8 % 2 else -v
            assert z % 16 == 12 and -84 <= z <= 92
            assert v*v <= 7728 + 8*z
    for v in range(-90, 95, 8):
        chi = 1 - 2*(((v+2)//8) % 2)
        assert (v+2) % 8 == 0
        if chi == 1:
            assert -82 <= v <= 94 and v*v <= 7708 + 12*v
        else:
            assert -90 <= v <= 86 and v*v <= 7740 - 4*v
        assert v*v <= 7740 + 4*v + 8*chi*v
    bounds = ((88**2+92**2)//2, 7728+8*46, 7740+4+8*47)
    assert bounds == (8104, 8096, 8120) and max(bounds) < 8192
    print("Upper bounds on the mean square under peak < 96", bounds)
    tex = Path(__file__).with_name("radius.tex").read_text()
    box = tex.split("from collections import Counter", 1)[1].split(r"\end{Verbatim}")[0]
    assert "".join(re.findall('"([0-9a-f]{64})"', box)) == lower.SEEDS[0]
    print("Seed in the main paper matches seed A.")


if __name__ == "__main__":
    main()
