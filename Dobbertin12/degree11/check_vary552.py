"""Transverse and projection tests for vary552.md. Python 3.10 and NumPy 2."""
from itertools import product
import numpy as np
from check_bal10 import definitions, wh
from check_vary544 import spaces


def model(b):
    if b != 268:
        return definitions(2*b)[0]

    def p(x):
        return (x.bit_count()+1)//2

    m = np.array([p(i % 16)+p((i//16) % 16)+p(i//256)-2 for i in range(1024)])
    return np.isin(m % 4, [0, 3]).astype(int)


def flats(b, w=552):
    h = wh(1-2*model(b))
    assert h[0] == 1024-2*b
    count = 0
    for i in range(1, 1024):
        j = np.arange(i+1, 1024)
        j = j[(i ^ j) > j]
        for a, c in product([1, -1], repeat=2):
            count += len(j)
            assert np.all(h[0]+a*h[i]+c*h[j]+a*c*h[i ^ j] != 4*(w-2*b))
    assert count == 697004
    print('B weight', b, 'affine eight-flats', count, 'matches 0')


def projection(b, k, d, expected, w=552):
    h = wh(model(b)).reshape(-1, 1 << k)
    cut = b+(1 << (d//2))*(b+512-(512 >> (d//2))-w)
    caps = []
    retained = []
    for a in range(max(0, d+k-10), min(d, k)+1):
        Xs = np.array(list(spaces(k, a)))
        cap = 0
        for Y in spaces(10-k, d-a):
            reps = [i for i in range(1 << (10-k)) if all(i ^ j > i for j in Y[1:])]
            sums = abs(h[np.array(reps)[:, None] ^ np.array(Y)]).sum(axis=1)
            vals = sums.max(axis=0)
            vals[0] = sums[0, 0]-b
            z = vals[Xs].sum(axis=1)
            cap = max(cap, int(z.max()))
            for idx in np.flatnonzero(z >= cut):
                retained.append((a, Xs[idx], Y))
        caps.append(cap)
    assert caps == expected
    print('B weight', b, 'rank', d, 'needed', cut, 'caps', caps,
          'retained projections', len(retained))
    for a, X, Y in retained:
        if b == 260:
            if d == 4:
                assert a == 0
            elif a != 6:
                assert a == 2
                assert any(int(i).bit_count() in (1, 6) for i in X)
        elif a == 0:
            assert Y == tuple(range(1 << d))
        else:
            assert a == 4 and Y == tuple(range(0, 1 << d, 16))
        if b == 264 and a == 4:
            for i in range(1, 16):
                costs = abs(h[:, i]).reshape(-1, 16).sum(axis=0) if d == 6 else abs(h[:, i])
                if d == 6:
                    assert costs[0]-max(costs[1:]) >= 48
                elif i.bit_count() in (2, 3):
                    assert costs[0]-max(costs[1:]) >= 40


def signs():
    h = wh(model(232))
    for d, value in [(4, -520), (6, -1288)]:
        u = np.array([(-1)**(i.bit_count()//2) for i in range(1, 1 << d)])
        f = h[1:1 << d]
        assert abs(f).sum() == -value and u @ f == value
        assert all(abs(h[i]) == 48 for i in range(1, 1 << d) if i.bit_count() <= 2)
    h = wh(model(260)).reshape(16, 64)
    for i in range(64):
        if i.bit_count() in (2, 5):
            assert h[0, i] == 44 and max(abs(h[1:, i])) <= 12
        for j in range(1, 16):
            axial = j % 4 == 0 or j < 4
            if i == 0:
                assert h[j, 0] == (76 if axial else 20)
            if i.bit_count() in (1, 6):
                assert h[0, i] == 28 and h[j, i] == (36 if axial else -20)
    f = h[0, 1:]
    u = np.array([(-1)**((i.bit_count()+1)//2) for i in range(1, 64)])
    assert abs(f).sum() == 1540 and u @ f == -1540
    h = wh(model(264)).reshape(4, 16, 16)
    assert np.array_equal(h, h.transpose(0, 2, 1))
    assert np.all(h[1:, 0, 0] == 80)
    for i in range(1, 16):
        if i.bit_count() in (1, 4):
            assert h[0, 0, i] == -40 and np.all(h[1:, 0, i] == -32)
        else:
            assert h[0, 0, i] == 48 and np.all(h[1:, 0, i] == -8)
    print('Sign and coset comparisons verified')


if __name__ == '__main__':
    for b in (232, 260, 264, 268):
        flats(b)
    projection(260, 6, 4, [636, 596, 580, 476, 500])
    projection(260, 6, 6, [1636, 1412, 1372, 1292, 1596])
    projection(264, 4, 4, [680, 600, 584, 520, 680])
    projection(264, 4, 6, [1640, 1432, 1384, 1432, 1640])
    signs()
