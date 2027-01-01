"""Cross-check the weight-564 quadratic signs via a five-plus-five split."""
from itertools import combinations
import numpy as np
from check_vary552 import model, wh
from check_vary568 import restrictions


def quadratic_parts(d):
    m = np.arange(1 << d)
    signs = np.ones((1, len(m)), dtype=np.int32)
    for a, b in combinations(range(d), 2):
        v = 1-2*((m >> a) & (m >> b) & 1)
        signs = np.vstack((signs, signs*v.astype(np.int32)))
    assert signs.shape == (1 << (d*(d-1)//2), 1 << d)
    return signs


def linear_terms(f):
    """All linear sign changes at once. Entries stay below 64 * 1024."""
    n = f.shape[1]
    for j in range(n.bit_length()-1):
        block = f.reshape(-1, 2, 1 << j)
        left, right = block[:, 0].copy(), block[:, 1].copy()
        block[:, 0], block[:, 1] = left+right, left-right
    return f


for d, expected in ((4, [1, 85, 27, 20]), (6, [1, 232, 2, 102])):
    signs = quadratic_parts(d)
    for b, count in zip((232, 260, 264, 268), expected):
        F = wh(model(b))
        F[0] = 0
        N = b+2**(d//2)*(b+512-(512 >> (d//2))-564)
        n = 0
        for row in restrictions(F, d, N) if b != 232 else [F[:1 << d]]:
            n += 1
            assert np.max(abs(row)) <= 1024
            assert not np.any(linear_terms(signs*row.astype(np.int32)) == -N)
        assert n == count
        print('Unpruned sign test', b, d, n, 'spaces, no match')
