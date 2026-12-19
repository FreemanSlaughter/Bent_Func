"""Numerical inputs to the local isolation argument in nearby.md.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from lower import SEEDS
from switch import walsh, signs, BASE, bent_masks


def check(label, seed, bound):
    F = signs(int(seed, 16), 2048)
    W = walsh(F)
    assert Counter(map(abs, W)) == {16: 256, 48: 1792}
    B = [int(abs(a) == 16) for a in W]
    P = [x if abs(x) == 48 else 0 for x in W]
    Y = walsh(B)
    assert Y[0] == 256 and Y[64:512:64] == [160]*7
    assert max(abs(y) for i, y in enumerate(Y) if i & ~448) == 32
    marked = [sum(b for i, b in enumerate(B) if i & 448 == j*64)
              for j in range(8)]
    assert marked == [172]+[12]*7
    maximum = max(s*y for s, y in zip(F, walsh(P)))
    assert maximum == bound
    rows = [[(x//48 if (a & 448) == 64*j else 0) for a, x in enumerate(P)]
            for j in range(8)]
    star = [sum(v) for v in zip(*rows[1:])]
    assert max(abs(y) for row in rows[1:] for y in walsh(row)) == 34
    assert max(map(abs, walsh(star))) == 54
    test = walsh(3*x+y for x, y in zip(star, rows[0]))
    assert max(x*y for x, y in zip(F, test)) <= 156
    planes = []
    for j in range(1, 8):
        points = [a for a, b in enumerate(B) if b and (a & 448) == 64*j]
        L = {i ^ k for i in points for k in points}
        assert len(L) == 16 and all(i ^ k in L for i in L for k in L)
        assert all(L & M == {0} for M in planes)
        planes.append(L)
    # Center the large-coefficient signs on each nonzero w-frequency block.
    V = [0]*2048
    for a in range(0, 2048, 64):
        if not a & 448:
            continue
        block = [i for i in range(a, a+64) if P[i]]
        assert len(block) == 61
        bias = sum(P[i]//48 for i in block)
        for i in block:
            V[i] = 61*(P[i]//48) - bias
    weighted = [s*y for s, y in zip(F, walsh(V))]
    assert weighted[::64] == [0]*32
    minimum = min(y for i, y in enumerate(weighted) if i & 63)
    assert minimum == 1568
    print("Seed", label, "B counts", marked, "max signed transform of W on P", maximum,
          "min signed transform of V outside fiber", minimum)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for args in zip("AB", SEEDS, (2496, 2688)):
        check(*args)
    assert 2688*48//96 == 1344
    assert all(4*(78+12*(2**r-1)) < 96*(8-2**(3-r)) for r in (1,2,3))
    neighbors = sorted(m for m in bent_masks() if 0 < (m ^ BASE).bit_count() <= 6)
    assert len(neighbors) == 252
    assert Counter((m ^ BASE).bit_count() for m in neighbors) == {4: 60, 6: 192}
    print("All other optimal mask choices within distance 48")
    for i in range(0, len(neighbors), 10):
        print(" ".join(f"{m:04x}" for m in neighbors[i:i+10]))
