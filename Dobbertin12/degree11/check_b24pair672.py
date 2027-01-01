"""Check records 26 and 27 at e <= 582. See b24pair672.md."""
import ctypes as ct
from itertools import combinations
from pathlib import Path

import numpy as np
import check_high656hi as H
from check_cubic672 import enc, kernels, ops


def terms(mask, n):
    """Polar coordinates are in strict lower triangular order."""
    return [(1 << i) | (1 << j)
            for i in range(1, n) for j in range(i)
            if mask >> (i * (i - 1) // 2 + j) & 1]


def square(p):
    g = set()
    for a, b in combinations(terms(int(p), 8), 2):
        if not a & b:
            g ^= {a | b}
    return g


def periods(p, directions):
    """Verify the weight floors and recover the six forced periods."""
    lib = ct.CDLL('./joint.so')
    assert lib.setup() == 200787
    p = np.ascontiguousarray(p, np.int32)
    assert H.sj.ranks(p[None])[0].tolist() == [3, 2, 3, 2, 3, 3, 3, 3]
    out = np.empty((10, 10), np.int32)
    count = lib.joint(ct.c_void_p(p.ctypes.data), 582,
                      ct.c_void_p(out.ctypes.data), len(out))
    assert count == 1
    assert out[0].tolist() == [16, 32, 0, 32, 0, 32, 32, 32, 32, 576]
    g = [square(v) for v in p]
    assert g[1] == g[3]
    result = {}
    for k in (0, 2, 4, 5, 6, 7):
        f = g[k] ^ g[1]
        assert kernels([ops(f, 1 << i) for i in range(8)]) == [0]
        ann = kernels([enc({a ^ (1 << i) for a in f if a >> i & 1})
                       for i in range(8)])
        assert len(ann) == 2
        result[k] = int(directions[ann[1]])
    return result


def contradiction(rows):
    """Binary echelon insertion, with bit zero reserved for the RHS."""
    pivots = {}
    for v in rows:
        while v > 1:
            k = v.bit_length()
            if k not in pivots:
                pivots[k] = v
                break
            v ^= pivots[k]
        if v == 1:
            return len(pivots)
    raise AssertionError('consistent linear system')


def restrictions(c, labels, periods):
    for k in range(8):
        for x in np.flatnonzero(labels == k):
            if k in (1, 3):
                yield c[x]
            else:
                yield c[x] ^ c[x ^ periods[k]]


H.W = 672
d, _, get, _ = H.prepare('b24')
n, r, *data = map(int, Path('genb24.in').read_text().split())
assert n == d == 10 and r == 15
lines = Path(__file__).with_name('b24_masks672.txt').read_text().splitlines()
masks = {26: 9016270229872704, 27: 9016270229872720}
for i, mask in masks.items():
    assert lines[i].split()[0] == str(mask) and '49:582' in lines[i].split()[1:]

a, b, c, t = np.loadtxt('cb24', int)[8].tolist()
assert [a, b, c, t] == [2, 16, 512, 1]
X = np.arange(2048)
labels = H.par(X & a) + 2 * H.par(X & b) + 4 * H.par(X & c)
# Here the three omitted coordinates are axes, so increasing order gives
# exactly the direction coordinates used in H.prepare.
directions = np.flatnonzero(labels == 0)
p = get(masks[26])[8]
assert np.array_equal(p, get(masks[27])[8])
forced = periods(p, directions)
print('Cut 8 periods by label', forced)
monomials = [m for m in range(2048) if m.bit_count() <= 4]
ev = [sum(2 << j for j, m in enumerate(monomials) if x & m == m)
      for x in range(2048)]
for i, mask in masks.items():
    phase = data[:r] + terms(mask, 11)
    lift = sum((X & m == m).astype(int) for m in phase) // 2 % 2
    word = [v | int(y) for v, y in zip(ev, lift)]
    rank = contradiction(restrictions(word, labels, forced))
    print(i, mask, 'inconsistent at rank', rank)
    assert rank == 357
