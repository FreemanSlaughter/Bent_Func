"""Degree nine, weight 624. Class E. Run with NumPy 2 and assertions enabled."""
from itertools import combinations
from check_nine608hi import excludes
from collections import Counter
from functools import cache
import io
import subprocess
import sys
import numpy as np
from check_planes448 import wh
import check_nine576j as sj
C = np.arange(48, 384, 2)
ROW, COL = np.tril_indices(8, -1)

def model():
    x = np.arange(512)
    t = (x % 8 == 0) ^ (x // 8 % 8 == 0)
    q = x >> 7 & x >> 8 & 1 ^ (1 ^ x) & (1 ^ x >> 3) & 1
    t = t ^ x >> 6 & q
    assert t.sum() == 156
    assert Counter(4 * abs(wh(1 - 2 * t)[1:])) == {32: 345, 96: 109, 160: 36, 224: 18, 352: 3}
    return t

def header(t):
    x = np.arange(512)
    a = t.copy()
    for j in range(9):
        m = x[x >> j & 1 == 1]
        a[m] ^= a[m ^ 1 << j]
    terms = list(np.flatnonzero(a))
    gens = []
    for h in x[1:]:
        z = wh(t ^ t[h ^ x])
        assert z[0] > 0
        for m in np.flatnonzero(abs(z) == z[0])[1:]:
            gens.append((int(h), int(m)))
    src = [9, len(terms), *terms, len(gens), *sum(map(list, gens), []), 0]
    assert len(gens) == 27
    return ' '.join(map(str, src)) + '\n'

def cuts(t):
    # Retain every normal space with an inactive six-flat in the core.
    z = np.arange(8)
    H = 1 - 2 * (np.bitwise_count(z[:, None] & z).astype(int) % 2)
    coeff = wh(t)
    ns = np.array([w for b, w in sj.spaces(3, 512)])
    assert len(ns) == 788035
    for w in ns[np.min(coeff[ns] @ H, axis=1) == 0].tolist():
        U = [j for j in range(512) if all((not (j & k).bit_count() % 2 for k in w))]
        cs = list(sj.cosets(U, 512))
        zeros = [c for c in cs if not any(t[c])]
        assert len(zeros) == 1
        b = []
        for a in U:
            if a not in sj.span(b):
                b.append(a)
        assert len(b) == 6
        yield (b + [512, 1024], [c[0] for c in cs], zeros[0])

def matrix(L):
    A = np.zeros((len(L), 512), int)
    for j, (_, _, z) in enumerate(L):
        A[j, z] = 1
    return A

@cache
def budget(f):
    # Maximum b at each even c, ignoring charges.
    hs = np.cumsum([16 * x for x, n in f for _ in range(n)] + [0] * 2048)
    d = np.arange(274, 1002, 2)
    bound = hs[1023 + d // 2] // 32 - 128 - 4 * d
    assert np.all(np.diff(bound) <= 0) and bound[-1] < 0 and (bound[0] < 3 * 384)
    last = np.searchsorted(-bound, -3 * C, side='right') - 1
    return 8 * last // 3

def setup(L):
    # Build the incidence matrix and the evaluation points for the section polars.
    global t, A, w, U, D, Z0, Z1, Z2
    t = model()
    A = matrix(L)
    deg = A.sum(0)
    w = np.array([int(16 in deg[a == 1]) for a in A])
    assert A.shape == (127, 512) and w.sum() == 108 and ((w @ A).max() == 27)
    U = np.array([b for b, D, z in L])
    D = np.array([D for b, D, z in L])
    Z0 = D[:, :, None]
    Z1 = U[:, None, :] ^ Z0
    Z2 = Z1[:, :, ROW] ^ U[:, None, COL]

def phase(g, k, v):
    x = np.arange(2048)
    q = t[x % 512].copy()
    for j, (a, b) in enumerate(zip(*np.tril_indices(9, -1))):
        if g >> j & 1:
            q ^= x >> a & x >> b & 1
    for j, m in enumerate(v):
        if m:
            q ^= np.bitwise_count(x & m).astype(int) & x >> 9 + j & 1
    if k:
        q ^= x >> 9 & x >> 10 & 1
    return q

def pol(g, k, v):
    q = phase(g, k, v)
    a = q[Z1]
    return (a[:, :, ROW] ^ a[:, :, COL] ^ q[Z2] ^ q[Z0]).dot(1 << np.arange(28))

@cache
def bound(f):
    # Upper bounds on b and e for the same value of the even defect.
    hs = np.cumsum([16 * x for x, n in f for _ in range(n)] + [0] * 2048)
    d = np.arange(274, 1002, 2)
    e = hs[1023 + d // 2] // 32 - 128 - 4 * d
    ok = e >= 144
    return (4 * (d[ok] - 274) // 3, e[ok])

@cache
def J(h):
    # Floor for the inactive B weight at e = 144,...,1000.
    # h packs the five half-rank multiplicities in base nine.
    M = np.array([h // 9 ** i % 9 for i in range(5)]) @ Y
    assert M[-1] <= 480
    return np.array(sj.weights)[(M[:, None] <= np.arange(144, 1001)).argmax(0)]
Y = 3 * sj.mn
for h, row in enumerate(sj.mn):
    for i, w0 in enumerate(row):
        if h == 3 and w0 == 0:
            Y[h, i] += 16
        if h == 4:
            Y[h, i] += {0: 40, 16: 16, 24: 12, 28: 6}.get(w0, 0)

def charges(f, r, elow=480):
    b, e = bound(f)
    assert min(e) >= 144 and max(e) <= 1000
    h = np.sum(9 ** r, axis=1)
    y = np.array([J(int(i))[e - 144] for i in h])
    ok = (b >= y.max(0)) & (27 * b >= w @ y) & (e >= elow)
    return (b[ok], e[ok], y[:, ok])

def pairdata(row):
    G = list(map(sj.div, map(int, row)))
    return {(i, j): (sj.rk(G[i] ^ G[j]), sj.rk(G[i] ^ G[j], 2)) for i, j in combinations(range(8), 2)}

def good(d, h, a, b):
    return any((all((d[i, i ^ j][1] >= b and h[i] + h[i ^ j] == a for i in range(8) if i < i ^ j)) for j in range(1, 8)))

def greedy(y, b):
    # Only the final integer inequality is used.
    S = np.zeros(127, int)
    v = np.zeros(512, int)
    for j in range(150):
        if v.max() >= 45:
            break
        z = A @ (1 << v)
        k = np.argmin(np.where(y > 0, 100 * z // np.maximum(y, 1), 2 ** 62))
        S[k] += 1
        v += A[k]
        if S @ y > b * v.max():
            assert S @ y > b * (S @ A).max()
            return True
    return False

# Six fallback incidence multipliers, stored as hexadecimal digits.
EXTRA = {
    16846848: (12, '0000000000221100022110000000000000000000000000000000111100110000011110011000110000000022000000000003302200110000000111100001100'),
    545783808: (28, '0000000000000000000000003300000330004400000331100000333311000000022332200000002200222211000110033003300033000011330110000224400'),
    2625536: (12, '0000000000110002200110000000011000001111110001111000001120000000000112000000002200000101000220000010100000000031000000000003100'),
    4362141696: (32, '0000000000215500054110000000000000004400000440000001020101440000102010144000531000004301020430000430100111210012320120010110143'),
    1090519104: (16, '0000000031000003100000000022000002200000220000022003000000002100300001100100101100001112010110011110100022000011000003300000000'),
    4362076176: (25, '0000000000003200000320030002003000205200000520000011003300000001100330000000005100003300000510000330000015001100220001500330000'),
}

def capped(g,y,b):
    n, vec = EXTRA[g]
    p = np.array([int(x,16) for x in vec])
    return p @ y - 4 * np.maximum(0, p @ A - n).sum() > b * n

def phases(gen):
    result = subprocess.run([gen], input=header(t), capture_output=True, text=True, check=True)
    assert result.stderr.splitlines()[-1] == 'all cases 150571 132035'
    for line in io.StringIO(result.stdout):
        a, b, _ = line.split(':')
        k, g, *v = map(int, a.split())
        f = tuple((tuple(map(int, z.split('.'))) for z in b.split()))
        yield (f, g, k, v)

def screen(L, gen, exe):
    # The cost helper receives the generated phase records and the class-J tables.
    src = io.StringIO()
    print(len(L), (w @ A).max(), file=src)
    for (b, D, Z), wt in zip(L, w):

        def polar(h):
            return sum(((t[h] ^ t[h ^ b[a]] ^ t[h ^ b[e]] ^ t[h ^ b[a] ^ b[e]]) << a * (a - 1) // 2 + e for a in range(6) for e in range(a)))
        print(wt, *b[:6], *map(polar, D), file=src)
    print(len(C), len(sj.weights), *sj.weights, file=src)
    for row in sj.mn:
        print(*row, file=src)
    spect = {}
    data = io.StringIO()
    count = 0
    for f, g, k, v in phases(gen):
        count += 1
        if budget(f)[0] < 0:
            continue
        h = spect.setdefault(f, len(spect))
        print(h, g, k, *v + [0] * (2 - len(v)), file=data)
    print(len(spect), file=src)
    for f in spect:
        print(*budget(f), file=src)
    assert count == 132035
    result = subprocess.run([exe], input=src.getvalue() + data.getvalue(), capture_output=True, text=True, check=True)
    counts = tuple(map(int, result.stderr.split()))
    assert counts == (131534, 76267, 20514)
    F = list(spect)
    print('E phase cover and initial bounds', 150571, count, *counts, flush=True)
    for line in io.StringIO(result.stdout):
        u, g, k, v, vv, lo, hi = map(int, line.split())
        yield (u, F[u], g, k, v, vv, lo, hi)

def charge(a, d):
    z = {0: 10, 16: 5, 24: 3, 28: 2} if a == 4 else {0: 4} if a == 3 else {}
    return 3 * d + 4 * z.get(d, 0)

@cache
def zero_floor(a, s):
    return min((charge(a, d) for d in sj.weights if d >= s))

def strong(row, h, pure):
    # First exclude any zero below the target, then pair the positive sections.
    ranks = pairdata(row)
    need = 656 if pure else 600
    for i in range(8):
        minimum = charge(h[i], 0)
        for j in range(8):
            if i == j:
                continue
            a, b = ranks[min(i, j), max(i, j)]
            minimum += zero_floor(h[j], 2 + 2 * a + b if a else 0)
        if minimum < need:
            return False
    return good(ranks, h, 8 if pure else 7, 20 if pure else 22)

def main(gen, exe, path):
    types = ((15,), (15, 51), (15, 51, 195), (15, 113), (15, 240))
    assert [sj.rk(frozenset(q), 2) for q in types] == [6, 10, 14, 12, 12]
    L = list(cuts(model()))
    setup(L)
    short = pure = mixed = passed = small = certs = 0
    with open(path, 'w') as out:
        for u, f, g, k, v, vv, lo, hi in screen(L, gen, exe):
            p = pol(g, k, (v, vv))
            r = sj.ranks(p)
            order = np.argsort(-r.sum(1))
            assert any((excludes(p[j], min(158, hi)) for j in order))
            if hi < 160:
                continue
            short += 1
            assert k == 0 and v and vv
            x = int((r == 4).sum(1).max())
            if x == 8:
                j = np.argmax(r.min(1))
                assert strong(p[j], r[j], True)
                b, e, y = charges(f, r, 512)
                assert all(e <= 644)
                pure += 1
                if len(e):
                    passed += 1
                continue
            b, e, y = charges(f, r, 480)
            if not len(e):
                continue
            idx = passed
            passed += 1
            high = int(max(e))
            assert x in (0, 4)
            if x == 4:
                assert any((strong(p[j], r[j], False) for j in np.where(r.sum(1) == 28)[0])), (idx, g, v, vv)
            if x == 0 or high >= 768:
                assert (x == 4) == (u == 1062)
                print(idx, u, g, k, v, vv, int(min(e)), high, file=out)
                small += 1
                continue
            mixed += 1
            last = None
            for j in reversed(np.flatnonzero(e >= 600)):
                if last is None or np.any(last != y[:, j]):
                    assert greedy(y[:, j], b[j]) or capped(g, y[:, j], b[j])
                    certs += 1
                    last = y[:, j]
    print('E upper cap at least 160, pure, mixed, retained, certificates', short, pure, mixed, small, certs)
    assert (short, pure, mixed, small, certs) == (3011, 2723, 249, 39, 105)
if __name__ == '__main__':
    main(*sys.argv[1:])
