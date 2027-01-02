"""Degree-nine residue weight 664. Run with bash verify_664.sh."""
import os
import sys
import ctypes as ct
from collections import Counter
from functools import cache
from pathlib import Path

import numpy as np

import check_high656hi as H
import check_nine648 as cut


def classify():
    assert cut.survivors(664)[0] == [
        ("triples", 224, [(2, 0, 36)]), ("triples9", 296, 112), ("third", 312, 136)]
    assert cut.third_cut(136, 80, [], 'third') == [(56, 'B')]
    assert list(cut.T9[144]) == [(1, 0, 36)]
    assert all(k == 0 and l > 0 for k, l, s in cut.sums_triples(2)[96])
    # Independent unnormalized six-bit census. Every solution is a translate.
    X = np.arange(64)
    A = ((X & 7) == 0).astype(int) ^ ((X & 56) == 0)
    pw = np.uint64(1) << X.astype(np.uint64)
    tr = {(pw * A[X ^ j].astype(np.uint64)).sum() for j in X}
    q = cut.quadratics(6) ^ (pw * A.astype(np.uint64)).sum()
    assert len(tr) == 64 and set(q[np.bitwise_count(q) == 14]) == tr
    X = np.arange(2048)
    T = A[X & 63] ^ ((X >> 10) & ((X >> 6 & X >> 7) ^ (X >> 8 & X >> 9)))
    assert T.sum() == 664 and abs(H.wh(1-2*T)[1:]).max() == 432
    print('One class with minimum section 224. Six-bit words of weight 14:', len(tr))
    a = H.anf(T)
    with open('genp.in', 'w') as f:
        print(11, len(a), *a, file=f)
    with open('cp', 'w') as f:
        for i in range(1, 8):
            for j in range(1, 8):
                print(i, j << 3, 1024, 3, file=f)
    return T


def phases(n, d):
    assert d == 11
    with open('spec.txt') as f:
        for line in f:
            g, y = line.split(':')
            yield int(g), (tuple(tuple(map(int, row.split('.'))) for row in y.split()), False)


@cache
def budget(spec):
    f, unused = spec
    hs = np.cumsum([16*x for x, y in f for _ in range(y)] + [0]*2048)
    d = np.arange(296, 1002, 2)
    e = hs[1023 + d//2]//32 - 128 - 4*d
    b = (4*d - 1166)//3
    assert e[-1] < 240 and np.all(np.diff(e) <= 0) and e[0] < 768
    use = e >= 240
    return b[use], e[use]


def crosscheck(T):
    """Recompute all spectra from the ANFs, independently of the C++ prefilter."""
    masks = np.loadtxt('masks.txt', dtype=np.int64)
    assert len(masks) == len(set(masks)) == 66840
    expected = dict(phases('p', 11))
    assert len(expected) == 66803
    X = np.arange(2048)
    products = np.array([(X >> i) & (X >> j) & 1 for i in range(1, 11)
                         for j in range(i)], dtype=np.int16)
    for k in range(0, len(masks), 256):
        g = masks[k:k + 256]
        co = ((g[:, None] >> np.arange(55)) & 1).astype(np.int16)
        q = 1 - 2*((T.astype(np.int16) + co @ products) % 2)
        for j in range(11):
            w = q.reshape(len(g), -1, 2, 1 << j)
            a, b = w[:, :, 0], w[:, :, 1]
            a[:], b[:] = a+b, a-b
        assert not (q % 16).any()
        a = np.sort(abs(q)//16, axis=1)
        for v, mag in zip(g, a):
            if mag[-1172:].sum() < 8*(32 + 296 + 60):
                assert v not in expected
            else:
                counts = np.bincount(mag)
                assert expected.pop(v)[0] == tuple((i, int(counts[i])) for i in
                                                    range(len(counts)-1, 0, -1) if counts[i])
    assert not expected
    print('Independent spectrum comparison passed for all 66840 masks.')


if __name__ == '__main__':
    assert __debug__
    os.chdir(sys.argv[1])
    T = classify()
    crosscheck(T)
    H.W, H.phases, H.budget = 664, phases, budget
    H.lib = ct.CDLL('./pair.so')
    H.lib.setup()
    d, A, get, top, left, total = H.one('p')
    assert total == 66803 and A.shape == (49, 2048) and A.sum(0).max() == 16
    (g, spec, hi, lo), = left
    assert (g, hi, lo) == (52810918136064, 577, 552)
    x = get(g)
    r = H.sj.ranks(x)
    b, e = budget(spec)
    ok = (e >= lo) & (e <= hi)
    b, e = b[ok], e[ok]
    assert len(b) == 4 and (r == 3).all(1).sum() == 36
    print('After pairs', len(left), 'mask', g, 'budget steps', len(b))
    Y = H.floors(x, r, e, [0]*len(A))
    for B, E, y in zip(b, e, Y.T):
        print('b', B, 'e', E, 'floors', dict(sorted(Counter(map(int, y)).items())),
              'required', y.sum(), 'available', B*16)
        assert y.sum() > B*16
    print('No phase remains at weight 664.')
