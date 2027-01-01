"""Additional check of the terminal sign sums at 552 and 556.

Enumerate every quadratic sign with positive value at zero on the spaces
left in vary552.md and gap556.md after discarding nonzero graph maps.
"""
from itertools import combinations
from math import comb
import numpy as np
from check_vary552 import model, wh
from check_vary544 import spaces


def bases(b, d, h):
    if b == 232:
        yield [1 << i for i in range(d)]
    elif b == 264:
        for offset in [0, 4]:
            yield [1 << (i+offset) for i in range(4)] + [1 << (i+8) for i in range(d-4)]
    else:
        last = [1 << i for i in range(6, 10)]
        if d == 4:
            yield last
        else:
            yield [1 << i for i in range(6)]
            for X in spaces(6, 2):
                if sum(abs(h[x+64*y]) for x in X for y in range(16))-b >= 1476:
                    yield [X[1], X[2]] + last


def check(d, weights=(552, 556), models=(232, 260, 264)):
    n = 1 << d
    slopes = np.arange(n)
    x = np.arange(n)
    par = np.array([1-2*(i.bit_count() % 2) for i in range(1 << comb(d, 2))])
    linear = par[slopes[:, None] & x]
    xy = sum((((x >> i) & (x >> j)) & 1) << k
             for k, (i, j) in enumerate(combinations(range(d), 2)))
    quad = par[np.arange(1 << comb(d, 2))[:, None] & xy]
    for b in models:
        h = wh(model(b))
        tested = 0
        for basis in bases(b, d, h):
            points = [0]
            for a in basis:
                points += [v ^ a for v in points]
            assert len(set(points)) == n
            vals = h[points].copy()
            assert vals[0] == b
            vals[0] = 0
            sums = (quad*vals) @ linear
            for w in weights:
                m = 512-(512 >> (d//2))
                target = (1 << (d//2))*(w-b-m)-b
                assert not np.any(sums == target)
            tested += 1
        assert tested == (22 if b == 260 and d == 6 else 2 if b == 264 else 1)
        print('Rank', d, 'weight', b, 'spaces', tested,
              'signs per space', sums.size, 'matches 0 at', weights)


if __name__ == '__main__':
    for rank in (4, 6):
        check(rank)
