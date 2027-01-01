"""Weight 568 and nonzero radical difference. See vary568.md and gap564.md."""
import numpy as np
from itertools import product

from check_start560 import core
from check_vary552 import wh, spaces
from check_gap564 import check_signs
from check_r10pairs import Q, forms, gram, hr, mul, sq


def word(b, j):
    if b != 276:
        return core(b, j)
    x = np.arange(1024)

    def p(u):
        return (np.bitwise_count(u).astype(int)+1)//2

    m = p(x & 48)+p(x & 192)+p(x & 768)
    if j == 1:
        m -= p(x & 15)
        correction = ((x & 48) == 0)*(((x >> 6) ^ (x >> 9)) & 1)
    else:
        m += p(x & 15)-2
        correction = 0
    return np.isin(m % 4, [0, 3]).astype(int) ^ correction


def rank_two(B):
    h = wh(1-2*B)
    n = 0
    for i in range(1, 1024):
        j = np.arange(i+1, 1024)
        j = j[(i ^ j) > j]
        for a, c in product([1, -1], repeat=2):
            n += len(j)
            assert not np.any(h[0]+a*h[i]+c*h[j]+a*c*h[i ^ j] == 4*(568-2*B.sum()))
    assert n == 697004


def restrictions(F, d, target):
    # Project onto the first five bits. Build every linear graph incrementally.
    H = F.reshape(32, 32)
    for a in range(max(0, d-5), min(5, d)+1):
        Xs = np.array(list(spaces(5, a)))
        for Y in spaces(5, d-a):
            reps = np.array(sorted({min(i ^ j for j in Y) for i in range(32)}))
            sums = abs(H[np.array(Y)[None, :] ^ reps[:, None], :]).sum(axis=1)
            cap = sums.max(axis=0)
            cap[0] = sums[0, 0]
            for ii in np.flatnonzero(cap[Xs].sum(axis=1) >= target):
                X = Xs[ii]
                budget = cap[X].sum()-target
                cost = np.zeros((32, 32), int)
                cost[reps, :] = cap-sums
                tracks = np.zeros((1, 1), int)
                spent = np.array([0])
                for r in range(a):
                    new = tracks[:, None, :] ^ reps[None, :, None]
                    idx = X[1 << r:2 << r]
                    excess = spent[:, None]+cost[new, idx].sum(axis=2)
                    j, l = np.where(excess <= budget)
                    spent = excess[j, l]
                    tracks = np.concatenate([tracks[j], new[j, l]], axis=1)
                for row in tracks:
                    pts = [x | ((z ^ y) << 5) for x, z in zip(X, row) for y in Y]
                    assert len(set(pts)) == 1 << d and abs(F[pts]).sum() >= target
                    yield F[pts]


def main():
    candidates = [p for p in forms() if hr(p) == 4
                  and gram(tuple(sorted(mul(sq(Q), p)))) <= 44]
    assert candidates and {hr(set(p) ^ set(Q)) for p in candidates} == {1}
    print('Complementary rank two at product weight 44')
    for b, j, size4, size6 in [(232, 1, 1, 1), (260, 1, 85, 232), (264, 1, 47, 132),
                               (268, 1, 45, 132), (272, 1, 43, 21), (272, 2, 9, 51),
                               (272, 3, 2, 2), (276, 1, 0, 0), (276, 2, 0, 0)]:
        B = word(b, j)
        assert B.sum() == b
        rank_two(B)
        F = wh(B)
        F[0] = 0
        for d, expected in [(4, size4), (6, size6)]:
            if b == 276:
                assert (568-2*b)**2 < 512-(512 >> (d//2))
                continue
            target = b+(1 << (d//2))*(b+512-(512 >> (d//2))-568)
            if b == 232:
                assert target > (400 if d == 4 else 1104)
                check_signs(F[:1 << d], target)
            else:
                count = 0
                for vals in restrictions(F, d, target):
                    count += 1
                    check_signs(vals, target)
                assert count == expected
        print('Weight', b, 'model', j, 'affine flats 697004, sign spaces', size4, size6, 'no matches')


if __name__ == '__main__':
    main()
