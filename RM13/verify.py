"""Construct and verify all four full truth tables, with no transform code.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from pathlib import Path
import sys

from lower import SEEDS


def witnesses():
    for seed, suffix in zip(SEEDS, ("", "-alt")):
        f = int(seed, 16)
        for change, prefix in ((False, "word"), (True, "switched")):
            bits = []
            for x in range(8192):
                t = x >> 11
                s = (x >> 9) & 3
                y = ((f >> (x % 2048)) & 1) ^ (t == 3)
                if change and x & 63 == 0 and s == t:
                    y ^= 1
                bits.append(y)
            word = sum(y << x for x, y in enumerate(bits))
            yield prefix + "4048" + suffix, word, change


def translations(word, coordinates):
    # Generate w(x+h) in order of h, by swapping the two halves
    # of all blocks of the indicated size at each stage.
    shifts = [word]
    for j, high in enumerate(coordinates):
        shifts += [((w & high) >> (1 << j)) | ((w << (1 << j)) & high)
                   for w in shifts]
    return shifts


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    gen = sys.argv[1:] == ["--generate"]
    if not gen and sys.argv[1:]:
        raise SystemExit("Run with no arguments to check, or --generate to rebuild.")
    coordinates = [sum(1 << x for x in range(8192) if (x >> j) & 1)
                   for j in range(13)]
    affine = [0, (1 << 8192)-1]
    for v in coordinates:
        affine += [v ^ w for w in affine]
    family = set(affine)
    assert len(family) == 16384
    for (name, word, changed), count in zip(witnesses(), (6840, 5874, 6882, 5790)):
        path = Path(__file__).with_name(name + ".hex")
        if gen:
            path.write_text(f"{word:02048x}\n", encoding="ascii")
        assert path.read_text(encoding="ascii").strip() == f"{word:02048x}"
        distances = Counter((word ^ x).bit_count() for x in affine)
        assert distances == {4048: 7168, 4080: 1024, 4112: 1024, 4144: 7168}
        derivatives = [word ^ w for w in translations(word, coordinates)[1:]]
        directions = [h for h, d in enumerate(derivatives, 1) if d in family]
        assert directions == ([] if changed else [2048, 4096, 6144])
        assert sum(d.bit_count() == 4096 for d in derivatives) == count
        if not changed:
            original = word
        assert (word ^ original).bit_count() == 32 * changed
        print(name, "distances", sorted(distances.items()))
        print("Balanced", count, "affine derivative directions", directions)


if __name__ == "__main__":
    main()
