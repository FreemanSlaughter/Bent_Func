"""Verify the limitations of parity on 1,428 ordered quadratic examples.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Python 3.10+ with no dependencies.
"""
from itertools import combinations
from pathlib import Path

N = 1 << 14
ONES = (1 << N) - 1
INPUT = [ONES // ((1 << (1 << i)) + 1) << (1 << i) for i in range(14)]
PAIRS = list(combinations(range(14), 2))
QUADRATICS = [INPUT[i] & INPUT[j] for i, j in PAIRS]
DEGREE_ELEVEN = sum(1 << i for i in range(N) if i.bit_count() == 11)


def require(condition):
    if not condition:
        raise ValueError("A check failed")


def rank(rows):
    pivots = {}
    for v in rows:
        while v and v.bit_length() in pivots:
            v ^= pivots[v.bit_length()]
        if v:
            pivots[v.bit_length()] = v
    return len(pivots)


def anf(bits):
    for i, mask in enumerate(INPUT):
        bits ^= (bits << (1 << i)) & mask
    return bits


def indicator(vectors):
    x = ONES
    for v in vectors:
        x &= v
    return x


def truth(p):
    r = 0
    for i, v in enumerate(QUADRATICS):
        if p >> i & 1:
            r ^= v
    return r


def polar(p):
    rows = [0]*14
    for h, (i, j) in enumerate(PAIRS):
        if p >> h & 1:
            rows[i] ^= 1 << j
            rows[j] ^= 1 << i
    return rows


def check(polys):
    require(len(polys) == 6 and all(0 < p < 1 << 91 for p in polys))
    span = [0]
    for p in polys:
        span += [p ^ v for v in span]
    require(all(rank(polar(p)) == 14 for p in span[1:]))
    coords = list(map(truth, polys))
    product = anf(indicator(coords))
    require(max(i.bit_count() for i in range(N) if product >> i & 1) == 11)
    rows = []
    for i in range(6):
        partial = indicator(coords[:i] + coords[i+1:])
        rows.extend(anf(partial & x) & DEGREE_ELEVEN for x in INPUT)
    require(rank(rows) == 70)
    require(rank(rows + [product & DEGREE_ELEVEN]) == 71)
    return tuple(sorted(span))


def main():
    lines = Path(__file__).with_name("quadratics.txt").read_text().splitlines()
    maps = {tuple(int(z, 16) for z in line.split()) for line in lines}
    require(len(maps) == 1428)
    spaces = {check(p) for p in maps}
    require(len(spaces) == 1356)
    print(len(maps), "ordered quadratic (14,6)-bent maps.")
    print(len(spaces), "different polar spaces before input equivalence.")
    print("Every all-ones fiber has indicator degree 11.")
    print("Every homogeneous cubic parity matrix has rank 70, rising to 71 with the odd row.")


if __name__ == '__main__':
    main()
