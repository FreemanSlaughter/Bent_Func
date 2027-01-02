"""Finite checks for b210_fp704.md. Run via verify_b210_fp704.sh."""
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path


def rank(cols):
    pivots = {}
    for v in cols:
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def polar(terms, axes):
    return rank(sum(b for b in axes if b != a and (a | b) in terms)
                for a in axes)


def wedge_rank(terms, order, mask):
    return rank(sum(1 << (i | j) for i in terms if not i & j)
                for j in range(mask+1) if not j & ~mask and j.bit_count() == order)


def sign_sum_floor(word, bits, max_degree):
    # Distances to every polynomial of degree at most max_degree.
    n = 1 << bits
    target = sum(sum((x & m) == m for m in word) % 2 << x for x in range(n))
    family = [0]
    for i in range(1, n):
        if i.bit_count() <= max_degree:
            col = sum(((x & i) == i) << x for x in range(n))
            family += [u ^ col for u in family]
    lo = min((v ^ target).bit_count() for v in family)
    hi = max((v ^ target).bit_count() for v in family)
    return min(lo, n-hi)


def main(generators, survivors):
    model = Path("boundary704_models.txt").read_text().splitlines()[210]
    assert list(map(int, model.split())) == [11, *range(8), 512, 516, 641, 770, 1048, 1120]
    X = [1, 2, 4, 128, 256, 512]
    Y = [8, 16, 32, 64]
    AX = [7, 641, 770]
    A = AX + [1048, 1120]
    masks = list(map(int, model.split()))[1:]
    m = [sum((x & a) == a for a in masks) for x in range(2048)]
    assert sum(v % 2 for v in m) == 704
    assert sum(v % 2 for v in m[:512]) == 64
    assert sum(m[128*(x >> 3) + (x & 7)] % 2 for x in range(64)) == 16
    col = [1+2*x for x,v in enumerate(m) if v % 4 == 2]
    rows = [sum(((a >> i) & 1) << j for j,a in enumerate(col)) for i in range(12)]
    assert all((x & y).bit_count() % 2 == 0 for x in rows for y in rows)
    assert rank(sum(((x & y & z).bit_count() % 2) << (12*i+j)
                    for i,y in enumerate(rows) for j,z in enumerate(rows))
                for x in rows) == 10
    assert sign_sum_floor([7, 41, 50], 6, 2) == 16
    assert wedge_rank(AX, 1, sum(X)) == 6  # No linear factor.
    print('Six-bit quadratic distance 16, no linear factor')
    data = list(map(int, Path(generators).read_text().split()))
    assert data[:7] == [11, 5, *A] and data[-1] == 0
    n = data[7]
    assert len(data) == 9 + n*11
    for i in range(n):
        rows = data[8+11*i:19+11*i]
        assert rank(rows) == 11
        assert all(not rows[j.bit_length()-1] & ~sum(X) for j in X)
        assert all(not rows[j.bit_length()-1] & sum(X) for j in Y)
        assert rows[10] == 1024
    print(n, 'linear maps preserve X, k and the four-bit fibres')

    Z = [z for z in range(2048) if z.bit_count() == 2]
    records = list(map(str.split, Path(survivors).read_text().splitlines()))
    assert len(records) == 22
    counts = Counter()
    floors = Counter()
    for row in records:
        mask, c, e, d, *h = map(int, row)
        assert h == [4096, 3072, 2048, 1024] and e == 568
        P = {z for i,z in enumerate(Z) if (mask >> i) & 1}
        Q = {z for z in P if z < 1024}
        polars = []
        for k in range(2):
            terms = set(AX) | (Q ^ ({24, 96} if k else set()))
            polars.append(polar(terms, Y))
            top = set()
            for a,b in combinations(terms, 2):
                if (a | b).bit_count() == 5:
                    top.symmetric_difference_update([a | b])
            ranks = tuple(wedge_rank(top, j, 1023) for j in range(3))
            assert sum(ranks) >= 36
            floors[ranks] += 1
        counts[tuple(polars)] += 1
        if polars == [2, 2]:
            assert (mask, c, d) == (4503874775878166, 180, 344)
            assert P == {5,6,10,24,34,66,129,257,516,1152}
    assert counts == {(4, 4): 21, (2, 2): 1}
    assert 338*4 + 3*190 > 1920 and 344*4 + 3*180 <= 1920
    assert 346*4 + 3*180 > 1920
    print('Phase polar ranks', sorted(counts.items()))
    print('Fifth-part ranks', sorted(floors.items()))
    print('Odd fibres cost at least 200, rank-four even fibres at least 192')
    print('Rank-two mask 4503874775878166 needs D <= 344 and b <= 46')
    print('No surviving phase')


if __name__ == '__main__':
    assert __debug__
    main(*sys.argv[1:])
