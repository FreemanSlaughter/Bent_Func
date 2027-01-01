"""Integer comparisons for the first remaining weight. See model548.md."""
from itertools import product
import numpy as np
from check_bal10 import definitions, wh
from check_vary544 import projected


def flats(b):
    h = wh(1-2*definitions(2*b)[0])
    count = 0
    for i in range(1, 1024):
        j = np.arange(i+1, 1024)
        j = j[(i ^ j) > j]
        for a, c in product([1, -1], repeat=2):
            count += len(j)
            assert np.all(h[0]+a*h[i]+c*h[j]+a*c*h[i ^ j] != 4*(548-2*b))
    assert count == 697004
    print('B weight', b, 'rank-two flats tested', count, 'matches 0')


def six(b):
    B = definitions(2*b)[0]
    f = wh(B)[:64]
    # Values on points of weights 0, 1, 2 fix a quadratic sign uniquely.
    S = np.array([(-1)**((i.bit_count()+(b == 260))//2) for i in range(64)])
    assert np.all(f[1:]*S[1:] <= 0)
    assert abs(f[1:]).sum() == (1288 if b == 232 else 1540)
    assert all(f[x] != 0 for x in range(64) if x.bit_count() <= 2)
    signs = wh(np.r_[S, np.zeros(960, dtype=int)])
    assert np.all(abs(signs) == 8)
    L = (1-signs//8)//2
    assert L.sum() == 448 and B.sum()+(B ^ L).sum() == 548
    D = wh(L*(1-2*B))
    vals, counts = np.unique(abs(D), return_counts=True)
    assert vals.tolist() == [4, 12, 28, 84] and counts.tolist() == [560, 336, 80, 48]
    assert D[0] == 548-2*b
    if b == 232:
        assert np.array_equal(L, [1 ^ (((x & 63).bit_count()//2) & 1)
                                  for x in range(1024)])
    print('B weight', b, 'rank six, transverse value at zero and peak',
          D[0], max(abs(D)))


projected()
for b in (232, 260):
    flats(b)
    six(b)
