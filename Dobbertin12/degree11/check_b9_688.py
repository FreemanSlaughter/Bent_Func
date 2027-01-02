"""Finish the 25 b9 phase records. See b9_688.md and verify_b9_688.sh."""
import ctypes as ct
from functools import cache
from itertools import combinations
from pathlib import Path

import numpy as np
import post_b688 as P
from check_joint656hi import unpack
from check_last624e import rad
from check_cubic672 import basis, kernels, ops, mul, lin, top as topd, coeffs, enc

assert __debug__
H = P.H
anf = H.anf
d, A, get, top = H.prepare('b9')
cuts = np.loadtxt('cb9', int)
assert d == 11 and A.shape == (19, 2048) and P.gram('b9') == (2, 9)
P.verify_fan(A, 9)
_, count, *terms = map(int, Path('genb9.in').read_text().split())
tm = terms[:count]
X = np.arange(2048)
source = Path(__file__).with_name('b688_remaining.txt')
records = [tuple(map(int, row.split()[1:])) for row in source.read_text().splitlines()
           if row.startswith('9 ')]
masks = [g for g, b, e in records]
assert len(records) == 25
lib = ct.CDLL('./scan.so')
assert lib.setup() == 200787

# Cubic moment equations adapted from check_b21_672.py.
def lift(tm):
    """Next binary digit of an integer sum of monomial indicators."""
    return np.array(sum(((X & m == m).astype(int) for m in tm)) // 2 % 2)


def phase_terms(i):
    return tm + [int((1 << a) + (1 << b)) for k, (a, b) in enumerate(zip(*np.tril_indices(11, -1))) if masks[i] >> k & 1]


def add(d, v):
    """Binary echelon insertion. Bit zero is reserved for the right side."""
    while v > 1:
        k = v.bit_length()
        if k not in d:
            d[k] = v
            return 0
        v ^= d[k]
    return v


def red(d, v):
    for k in sorted(d, reverse=True):
        if v >> k - 1 & 1:
            v ^= d[k]
    return v


def ev(X, d=4):
    """Evaluation rows for the unknown quartic, with bit zero left clear."""
    a = [m for m in range(2048) if m.bit_count() <= d]
    return [sum((2 << j for j, m in enumerate(a) if x & m == m)) for x in X.tolist()]
V = ev(X)


def ptr(x):
    return ct.c_void_p(x.ctypes.data)


def coord(j):
    """Use the direction basis chosen by H.prepare in increasing order."""
    y = np.flatnonzero(A[j])
    D = [0]
    for t in sorted(y ^ y[0]):
        if t not in D:
            D += [a ^ int(t) for a in D]
    return np.array(D) ^ y[0]


def pol(p):
    return [(1 << int(i)) + (1 << int(j)) for u, (i, j) in enumerate(zip(*np.tril_indices(8, -1))) if int(p) >> u & 1]


def sq(p):
    t = set()
    for a, b in combinations(p, 2):
        if not a & b:
            t ^= {a | b}
    return t


@cache
def reference(i, j):
    """Cubic parts of the lifted phase in a common basis of directions."""
    a, b, c, d = cuts[j]
    z = H.par(X & a) + 2 * H.par(X & b) + 4 * H.par(X & c)
    u = coord(j) ^ coord(j)[0]
    y = lift(phase_terms(i))
    offsets = [np.flatnonzero(z == t)[0] for t in range(8)]
    assert all(offsets[a] ^ offsets[b] == offsets[a ^ b] for a in range(8) for b in range(8))
    return [enc({s for s in anf(y[u ^ v]) if s.bit_count() == 3}) for v in offsets]

@cache
def rank_two_coeff(F):
    c, r = coeffs(F)
    return (c, [x for x in r if x and x.bit_length() < 256])


def cubic_compatible(i, j, K, exc=()):
    """Test the four affine moment equations on the eight cubic parts."""
    s = 0
    D = {}
    for k, p in enumerate(get(masks[i])[j]):
        c, r = (0, [1 << m for m in range(256) if m.bit_count() == 3]) if k in exc else coeff(frozenset(K ^ sq(pol(p))))
        # One 256-bit block per affine moment, ordered 1, label bits 0, 1, 2.
        f = sum(1 << (256*t) for t in range(4) if ((1 + 2*k) >> t) & 1)
        s ^= f * (c ^ reference(i, j)[k])
        for m in r:
            add(D, 2 * f * m)
    return red(D, 2 * s) == 0

@cache
def coeff(F):
    """Cubic part and possible differences for a minimum or second weight word."""
    K = basis(kernels([ops(F, 1 << i) for i in range(8)]))
    if len(K) == 2:
        return rank_two_coeff(F)
    assert len(K) == 4
    y = {0}
    for k in K:
        y = mul(y, lin(k))
    assert topd(y, 4) == set(F)
    return (enc(topd(y, 3)), [enc({m ^ 1 << i for m in F if m >> i & 1}) for i in range(8)])


def rigid(i, j):
    """Test the eight possibilities for a single unconstrained label."""
    a, b, c, _ = cuts[j]
    z = H.par(X & a) + 2 * H.par(X & b) + 4 * H.par(X & c)
    u = coord(j) ^ coord(j)[0]
    v = [x ^ int(y) for x, y in zip(V, lift(phase_terms(i)))]
    parts = []
    for k, p in enumerate(get(masks[i])[j]):
        D = {}
        for t in rad(int(p)):
            h = u[t]
            for x in np.flatnonzero(z == k):
                assert not add(D, v[x] ^ v[x ^ h])
        parts.append(list(D.values()))
    for skip in range(8):
        D = {}
        if not any(add(D, row) for k, block in enumerate(parts) if k != skip for row in block):
            return False
    return True


@cache
def scan(key, cap, unrestricted):
    p = np.array(key, np.int32)
    out = np.empty((10000, 12), np.uint64)
    n = lib.scan9(ptr(p), ptr(out), cap, int(unrestricted))
    return out[:n].tolist()


def check_cubics(i, j, row, exceptions):
    lo, hi, _, cost, *w = row
    K = set(unpack(lo + (hi << 64)))
    assert cost == 552 and sorted(w) == [16] + [24]*7
    return all(not cubic_compatible(i, j, K, exc)
               for exc in combinations(range(8), exceptions))


def thresholds(i, j, p, r, cap):
    """Return (max cap forcing 16, max cap forcing 28)."""
    t = int(sum(r == 3))
    floor = 3 * (16*int(sum(r == 2)) + 32*t) - 1
    if i in (0, 1) and t == 4 and min(r) == 2:
        assert cap <= 629 and rigid(i, j)
        floor = cap
    if t < 6:
        return floor, -1
    cap = min(cap, 599)
    # Sorting is harmless for weight costs. Keep label order for cubic equations.
    key = tuple(p) if i == 0 else tuple(sorted(p))
    for row in scan(key, cap, False):
        if i == 0 and check_cubics(i, j, row, 1):
            continue
        cap = min(cap, row[3]-1)
    return floor, min(floor, cap)


def allowances(i, b, e):
    q = sum(((X & m) == m).astype(int) for m in phase_terms(i)) % 2
    f = abs(H.wh(1-2*q))
    assert (f % 32 == 0).all() and (f//32 % 2).sum() == 512
    w = np.arange(16, b+1, 2)
    D = 2*((1208+3*w+7)//8)
    z = np.cumsum(np.sort(f)[::-1])[1023+D//2]//32 - 128 - 4*D
    return w, P.projection(f, q, w, np.minimum(z, e))


def verify(i):
    g, b, e = records[i]
    x = get(g)
    r = H.sj.ranks(x)
    assert r.max() <= 3
    steps = [thresholds(i, j, x[j], r[j], e) for j in range(19)]
    left = []
    for w, z in zip(*allowances(i, b, e)):
        y = [28 if z <= high else 16 if z <= low else 0 for low, high in steps]
        if P.fan(y, int(w), 9, 16):
            left.append((int(w), int(z)))
    if left:
        cap = max(z for w, z in left)
        if i == 0:
            assert cap <= 560
            rows = scan(tuple(x[3]), cap, True)
            assert all(check_cubics(i, 3, row, 0) for row in rows)
        else:
            assert cap <= 576
            out = np.empty((10000, 10), np.int32)
            assert lib.joint(ptr(np.ascontiguousarray(x[1], np.int32)), cap,
                             ptr(out), len(out)) == 0, (i, left)
    print(i, g, 'budgets after incidence', len(left),
          'max charge', max((z for w, z in left), default=0), 'remaining', 0, flush=True)


if __name__ == '__main__':
    for i in range(len(records)):
        verify(i)
