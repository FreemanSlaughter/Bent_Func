"""Classification at 572 from the transverse models. See vary572.md."""
from itertools import product
import numpy as np

from check_vary568 import word, restrictions
from check_vary552 import wh
from check_gap564 import check_signs
from check_r10pairs import Q, forms, gram, hr, mul, sq


def rank_two(B):
    h = wh(1-2*B)
    n = count = 0
    k = np.arange(1024)
    target = 572-2*B.sum()
    for i in range(1, 1024):
        j = np.arange(i+1, 1024)
        j = j[(i ^ j) > j]
        for a, c in product([1, -1], repeat=2):
            n += len(j)
            matches = j[h[0]+a*h[i]+c*h[j]+a*c*h[i ^ j] == 4*target]
            count += len(matches)
            for v in matches:
                D = h[k]+a*h[k ^ i]+c*h[k ^ v]+a*c*h[k ^ v ^ i]
                assert max(abs(D)) == 4*108
    assert n == 697004
    return count


def main():
    candidates = [p for p in forms() if hr(p) == 4
                  and gram(tuple(sorted(mul(sq(Q), p)))) <= 46]
    assert candidates and {hr(set(p) ^ set(Q)) for p in candidates} == {1}
    print('Complementary rank two at product weight 46')
    x = np.arange(1024)
    B = word(232, 1)
    L = x & (1 ^ (x >> 1) ^ (x >> 2) ^ (x >> 3)) & 1
    assert B.sum() == 232 and L.sum() == 256 and (B ^ L).sum() == 340
    assert max(abs(wh(L*(1-2*B)))) == 108
    print('Weight-572 model has section weights 232 and 340')
    for b, j, f, size4, size6 in [(232, 1, 7920, 1, 1), (260, 1, 42, 127, 302),
                                  (264, 1, 0, 47, 262), (268, 1, 0, 45, 232),
                                  (272, 1, 9, 43, 56), (272, 2, 12, 9, 51),
                                  (272, 3, 0, 2, 32)]:
        B = word(b, j)
        assert B.sum() == b and rank_two(B) == f
        F = wh(B)
        F[0] = 0
        for d, expected in [(4, size4), (6, size6)]:
            target = b+(1 << (d//2))*(b+512-(512 >> (d//2))-572)
            if b == 232:
                assert target > (400 if d == 4 else 1088)
                check_signs(F[:1 << d], target)
            else:
                count = 0
                for vals in restrictions(F, d, target):
                    count += 1
                    check_signs(vals, target)
                assert count == expected
        print('Weight', b, 'model', j, 'flats before peak test', f,
              'rank 4 and 6 spaces', size4, size6, 'no signed matches')


if __name__ == '__main__':
    main()
