"""Improve the joint incidence bound in the 696 class. See boundary680.md."""
import numpy as np
from collections import Counter
from itertools import product
import check_high656hi as H
from check_boundary680 import model

assert __debug__
T = model()
X = np.arange(2048)
products = np.array([(X >> i) & (X >> j) & 1 for i in range(11)
                     for j in range(i)], dtype=np.int16)
H.W = 696
d, A, get, top = H.prepare('a')
assert d == 11 and A.shape == (13,2048) and not A[:,1024:].any()
L = [(0,4), (1,5), (2,6)]
R = [(7,8), (9,10), (11,12)]
for i,j in product(L,R):
    assert A[list(i+j)].sum(0).max() == 2
live = []
tally = Counter()
for line in open('left'):
    g, hi, lo = map(int, line.split())
    q = (T + ((g >> np.arange(55)) & 1).astype(np.int16) @ products) % 2
    w = np.cumsum(np.sort(abs(H.wh(1-2*q)))[::-1])
    D = np.arange(310, 1002, 2)
    e = w[1023 + D//2] // 32 - 128 - 4*D
    b = (4*D-1222)//3
    ok = (e >= lo) & (e <= hi)
    b, e = b[ok], e[ok]
    assert len(e) and e.min() >= 240 and e.max() < 768
    p = get(g)
    r = H.sj.ranks(p)
    y = np.array([H.E.J(int(t))[e - 144] for t in (9 ** r).sum(1)])
    first = np.maximum(y.max(0), (y.sum(0)+6)//7)
    if not np.any(first+6 <= b):
        tally['single'] += 1
        continue
    pairs = np.array([y[list(i+j)].sum(0) for i,j in product(L,R)])
    second = np.maximum(first, (pairs.max(0)+1)//2)
    passed = np.flatnonzero(second+6 <= b)
    if len(passed):
        live.append((g, b[passed].tolist(), e[passed].tolist(), y[:,passed[0]].tolist()))
    else:
        tally['paired'] += 1
print('Eliminations', tally)
print('Live', len(live), sum(len(c) for g,b,c,y in live))
assert not live
assert tally == {'single': 462, 'paired': 10}
