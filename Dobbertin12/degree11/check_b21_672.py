"""Verify the last 17 masks and 219 budget pairs for b21. See b21_672.md."""
from pathlib import Path
from itertools import combinations
from functools import cache
import ctypes as ct
import numpy as np
import check_high656hi as H
import check_finish656 as F
from check_joint656hi import unpack
from check_last624e import rad
from check_cubic672 import basis, kernels, ops, mul, lin, top as topd, coeffs, enc
H.W = 672
lib = ct.CDLL('./b21.so')
assert lib.setup() == 200787
anf = H.anf
src = Path(__file__).resolve().parent
lines = (src / 'b21_masks672.txt').read_text().splitlines()
cuts = np.loadtxt('cb21', int)
groups = [[2, 3, 11, 12], [4, 5, 8, 9], [15, 16, 17, 18]]
L = sum(groups, [])
n = 'b21'
d, A, get, top = H.prepare(n)
mk = H.masks(n, d)
masks = [int(s.split()[0]) for s in lines]
X = np.arange(2048)
dimension, number, *data = map(int, Path('genb21.in').read_text().split())
assert dimension == 10 and number == 19
tm = data[:number]
T = sum(((X & m == m).astype(int) for m in tm)) % 2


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
    y = np.flatnonzero(np.tile(A[j], 2))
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


def labels(j):
    a, b, c, t = cuts[j]
    z = H.par(X & a) + 2 * H.par(X & b) + 4 * H.par(X & c)
    assert np.array_equal(z == t, np.tile(A[j], 2))
    return z


def rigid(i):
    """Impose radical invariance on all six rank-six sections of cut two."""
    D = {}
    c = [z + int(v) for z, v in zip(V, lift(phase_terms(i)))]
    z = labels(2)
    var = coord(2)
    p = get(masks[i])[2]
    assert sorted(H.sj.ranks(p[None])[0]) == [2] * 2 + [3] * 6
    for k, e in enumerate(p):
        if len(rad(int(e))) == 3:
            for v in rad(int(e)):
                h = var[v] ^ var[0]
                for s in np.flatnonzero(z == k):
                    if add(D, c[s] ^ c[s ^ h]):
                        return True
    return False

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


def medium(i, x):
    """Eliminate low-weight fourth parts and compare the central constraints."""
    g = masks[i]
    mu = H.slopes(d, g, top, mk)
    options = F.directions(d, g, top)
    used = set()
    stationary = 0
    for group in groups:
        fixed = set()
        for j in group:
            p = x[j]
            assert sorted(H.sj.ranks(p[None])[0]) == [2] * 2 + [3] * 6
            if mu[j]:
                m, h = max((options[v] for v in mk[j] if v in options))
                assert m == 128
                assert all(((h & row).bit_count() % 2 == 0 for t in p for row in F.rows(int(t))))
                assert lib.smin(ptr(p), h) > 616 and lib.min24(ptr(p), h) > 592
                stationary += 1
                continue
            out = np.empty((10000, 12), dtype=np.uint64)
            n = lib.scan(ptr(p), ptr(out))
            counts = [0, 0, 0]
            for lo, hi, a, cost, *w in out[:n].tolist():
                K = set(unpack(lo + (hi << 64)))
                assert cost == 576
                if w.count(0) == 2:
                    assert a == 16 and w.count(32) == 6
                    zeros = [k for k in range(8) if w[k] == 0]
                    assert all((sq(pol(p[k])) == K for k in zeros))
                    empty = np.isin(labels(j), zeros)
                    cells = np.unique(labels(6)[empty])
                    assert len(cells) == 2 and np.array_equal(np.isin(labels(6), cells), empty)
                    fixed.update((frozenset(sq(pol(x[6, k]))) for k in cells))
                    counts[0] += 1
                elif a == 16:
                    assert w == [24] * 8
                    assert all((not cubic_compatible(i, j, K, [k]) for k in range(8))), (i, j, K)
                    counts[1] += 1
                else:
                    assert a == 24 and sorted(w) == [16] * 2 + [24] * 2 + [28] * 4
                    assert not cubic_compatible(i, j, K, [k for k, t in enumerate(w) if t == 28]), (i, j, K)
                    counts[2] += 1
            assert counts == [1, 16, 8] and len(fixed) == 1, (i, j, counts)
        assert used.isdisjoint(fixed)
        used.update(fixed)
    return stationary


def geometry():
    """Check the top degree and the incidences of the twelve mixed cuts."""
    high = [2047 ^ t for t in anf((1 - T) * lift(tm)) if t.bit_count() >= 8]
    assert set(high) == {1024 + s for s in (192, 160, 132, 80, 68)}
    assert H.rank([sum((1 << (s ^ 1 << j) for s in high if s >> j & 1)) for j in range(11)]) == 5
    assert A[L].sum(0).max() == 6
    off = []
    for G in groups:
        m = A[G].sum(0)
        assert np.all(m[A[6] == 1] == 2)
        assert all((A[j] @ A[6] == 64 for j in G))
        off.append((m > 0) & (A[6] == 0))
    assert np.sum(off, axis=0).max() == 1
    assert all((A[a + b].sum(0).max() == 4 for a, b in combinations(groups, 2)))
    assert all((np.array_equal(T[Aflat], np.zeros(Aflat.sum(), int)) for Aflat in (np.tile(A[j], 2).astype(bool) for j in L + [6])))
    assert all((len(set(coord(j).tolist())) == 256 for j in L + [6]))


def verify():
    geometry()
    assert len(lines) == len(set(masks)) == 17
    total = 0
    for i, line in enumerate(lines):
        pairs = [tuple(map(int, s.split(':'))) for s in line.split()[1:]]
        x = np.ascontiguousarray(get(masks[i]), np.int32)
        ranks = H.sj.ranks(x)
        bins = [0] * 5
        for b, e in pairs:
            if e >= 672:
                if b < 12:
                    bins[0] += 1
                else:
                    assert b <= 22 and e <= 704
                    bins[1] += 1
            elif e >= 624:
                assert b <= 38 and e <= 640 and np.all((ranks[L] == 3).sum(1) >= 6)
                assert np.all(ranks[L] >= 2)
                bins[2] += 1
            elif e >= 576:
                assert b <= 46 and e <= 616 or (b <= 54 and e <= 592)
                bins[3] += 1
            else:
                bins[4] += 1
        if bins[1]:
            assert rigid(i)
        if bins[4]:
            cap = max((e for b, e in pairs if e < 576))
            assert cap <= 568
            out = np.empty((10, 10), dtype=np.int32)
            assert lib.joint(ptr(x[2]), cap, ptr(out), len(out)) == 0
        st = medium(i, x) if bins[3] else 0
        print(i, masks[i], *bins, 'stationary', st, flush=True)
        total += sum(bins)
    assert total == 219
    print('Excluded b21, all 17 masks and 219 allowances.')
if __name__ == '__main__':
    assert __debug__
    verify()
