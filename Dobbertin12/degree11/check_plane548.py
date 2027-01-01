"""Weight-192 quartic test. Requires check_flat548.py and NumPy."""
from collections import Counter
from itertools import combinations, product
import numpy as np
from check_flat548 import B, L, walsh


J = np.concatenate([B, B ^ L[:, None]]).ravel()
F = walsh(J)
assert F[0] == 548 and abs(F[1:]).max() == 84
ids = np.arange(2048)
six = np.array(list(combinations(range(11), 6)))


def independent(u):
    # All six-subsets have binary rank at least five.
    t = u[six].copy()
    for i in range(6):
        v = t[:, i, None]
        # Lowest nonzero bit of the pivot, or zero when v=0.
        t[:, i+1:] ^= v*((t[:, i+1:] & (v & -v)) != 0)
    return np.count_nonzero(t, axis=1).min() >= 5


def check(i, j, a, b):
    k = i ^ j
    # Least representatives of the dual quotient by <i,j>.
    use = ids[(ids < (ids ^ i)) & (ids < (ids ^ j)) & (ids < (ids ^ k))]
    assert len(use) == 512
    h = F[use]+a*F[use ^ i]+b*F[use ^ j]+a*b*F[use ^ k]
    assert not np.any(h % 4)
    h = h//4
    w = int(h[0])
    assert 164 < w <= 200
    scores = abs(h[1:])
    if w == 200: assert np.sort(scores)[-63:].sum() <= 1428
    if 3*(512-w)-np.sort(scores)[-15:].sum() >= 8*46:
        return False
    heavy = use[1:][scores > 20]
    assert len(heavy) == 11 and scores.max() <= 68
    # Check ranks directly in the quotient by first reducing pivot bits
    # of all cosets to zero. The least representatives already do this.
    assert independent(heavy)
    return True


def main():
    total = 0
    high, extra = Counter(), Counter()
    for i in range(1, 2048):
        js = ids[(ids > i) & ((ids ^ i) > ids)]
        total += 4*len(js)
        for a, b in product((1, -1), repeat=2):
            w4 = F[0]+a*F[i]+b*F[js]+a*b*F[js ^ i]
            for j, w in zip(js[w4 > 4*164], w4[w4 > 4*164]//4):
                high[int(w)] += 1
                if check(i, j, a, b): extra[int(w)] += 1
    print('Nine-flats', total, 'above 164', sum(high.values()), dict(high))
    print('Heavy-mask tests', sum(extra.values()), dict(extra))
    assert total == 4*2047*2046//6 and sum(extra.values()) == 364


if __name__ == '__main__':
    main()
