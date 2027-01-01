"""Section comparisons for the medium models at 640. See hard640.md."""
from ast import literal_eval
from collections import Counter
from itertools import combinations
from pathlib import Path
import json
import sys
import numpy as np
import check_nine576i as bi
import check_nine576j as sj
import check_nine608hi as H
from check_planes448 import wh
from check_r10pairs import sq
from check_nine624e import J
from check_smalltriples640 import rad as radical8, greedy
MODELS = {'6': (8, [11, 13, 49, 82, 134]),
 '8': (8, [13, 26, 49, 70, 131]),
 '9': (7, [7, 13, 14, 49, 82]),
 '10': (7, [13, 14, 35, 49, 82]),
 '11': (8, [13, 14, 49, 82, 131]),
 '11b': (7, [13, 14, 26, 38, 49, 67]),
 '12': (6, [7, 13, 26, 38, 49]),
 '12b': (7, [13, 14, 49, 50, 67]),
 '13': (7, [13, 26, 38, 49, 67]),
 '5b': (9, [13, 49, 82, 134, 259])}
INC = json.loads(Path(__file__).with_name('hard640.json').read_text())
Tdim = {i: d for i, (d, M) in MODELS.items()}

def Tv(i):
    d, M = MODELS[i]
    x = np.arange(1 << d)
    T = sum(((x & a == a).astype(int) for a in M)) % 2
    assert T.sum() * 2048 == 640 * len(T) and (not T[::4].any())
    assert max((a.bit_count() for a in M)) == 3
    return (d, M, None, None, T)

def valid(i, h):
    d, M = MODELS[i]
    top = Counter((a | 1 << j for a in M if a.bit_count() == 3 for j in range(d) if h >> j & 1 and (not a >> j & 1)))
    return any((n % 2 for n in top.values()))

def small_c(P, G, v):
    for m in sj.span(v):
        if m not in (1, 2, 3):
            continue
        a, b = [j for j in range(4) if (j & m).bit_count() % 2]
        ranks = [bi.rk(x ^ y, 1) for x, y in combinations(G, 2)]
        if P[a] != P[b] and min(ranks) > 4 and max(ranks) >= 7:
            return True
    return False

def word(i, k, g, v):
    d, M, Z, G, T = Tv(i)
    t = np.arange(2048)
    q = T[t % (1 << d)].copy()
    for a in range(d):
        for j in range(a):
            if g & 1:
                q ^= t >> a & t >> j & 1
            g >>= 1
    for j in range(k):
        q ^= t >> d + 2 * j & t >> d + 2 * j + 1 & 1
    for j, u in enumerate(v):
        q ^= np.bitwise_count(t & u).astype(int) & t >> d + 2 * k + j & 1
    return q

def full(i):
    d, M, Z, G, T = Tv(i)
    x = np.arange(1 << d)
    ns = np.array([s for b, s in sj.spaces(3, 1 << d)])
    z = np.arange(8)
    hs = 1 - 2 * (np.bitwise_count(z[:, None] & z).astype(int) & 1)
    I = np.where(wh(T)[ns] @ hs == 0)
    A = []
    B = []
    D = []
    F = []
    for c, j in zip(*I):
        s = ns[c, [1, 2, 4]]
        lab = np.bitwise_count(x[:, None] & s).astype(int) % 2 @ np.array([1, 2, 4])
        assert T[lab == j].sum() == 0
        b = []
        for h in x[lab == 0]:
            if h not in sj.span(b):
                b.append(int(h))
        b += [1 << k for k in range(d, 11)]
        A.append(lab == j)
        B.append(b)
        D.append([int(x[lab == j0][0]) for j0 in range(8)])
        F.append(ns[c])
    A = np.array(A, int)
    U = np.array(B)
    z0 = np.array(D)[:, :, None]
    z1 = z0 ^ U[:, None, :]
    z2 = z1[:, :, sj.I] ^ U[:, None, sj.J]
    w = np.array(INC[i], int)
    assert w.shape == (len(A),) and w.min() >= 0 and (0 < w.max() <= 10000)
    return (A, z0, z1, z2, np.array(F), w)

def check_hard(i, records):
    i = str(i)
    A, z0, z1, z2, F, w = full(i)
    counts = Counter()
    for f, t, k, g, v, *_ in records:
        q = word(i, k, g, v)
        assert Counter(abs(wh(1 - 2 * q))) == {0: 1024, 64: 1024}
        P = bi.pol9(q)
        G = list(map(sq, P))
        x = q[z1]
        p = (x[:, :, sj.I] ^ x[:, :, sj.J] ^ q[z2] ^ q[z0]).dot(1 << np.arange(28))
        r = sj.ranks(p)
        d = np.arange(282, 446, 2)
        b = 4 * (d - 281) // 3
        e = 1920 - 4 * d
        if Tdim[i] + 2 * k + len(v) < 11:
            assert np.array_equal(q[:1024], q[1024:])
            b = np.arange(206)
            e = (6168 - 30 * b) // 9
        minc = bi.floor9(P, G)
        ok = e >= max(144, 3 * minc)
        b, e = (b[ok], e[ok])
        y = np.array([J(int(h))[e - 144] for h in (9 ** r).sum(1)])
        t3 = (r == 3).all(1)
        z = np.any(np.isin(F, [a for a in sj.span(v) if valid(i, a)]), 1)
        tt = t3 & z
        y[tt] = np.maximum(y[tt], np.where(e < 624, 24, 16))
        m = np.array([max(Counter(map(radical8, map(int, row))).values()) for row in p[t3]])
        y[t3] = np.where((e < 576) & (e < 3 * (224 - 12 * m[:, None])), np.maximum(32, y[t3]), y[t3])
        ok = (y.max(0) <= b) & (w @ y <= b * (w @ A).max())
        if not any(ok):
            counts['weighted'] += 1
            continue
        if small_c(P, G, list(v)):
            assert i != "12b"  # stationarity already excluded by check_medium640
            ok &= e >= 432
        if any(ok) and any((H.excludes(p[j], 158) for j in np.argsort(-r.sum(1)))):
            ok &= e >= 480
        if not any(ok):
            counts['pair'] += 1
            continue
        last = None
        for j in reversed(np.where(ok)[0]):
            if last is not None and np.array_equal(last, y[:, j]):
                continue
            last = y[:, j]
            assert greedy(A, last, b[j]), (i, g, v, b[j], e[j])
        counts['extra'] += 1
    print('Model, cuts and exclusions', i, len(A), counts, flush=True)
    return sum(counts.values())
EXPECTED = dict(zip(MODELS, [18, 18, 20, 24, 141, 5, 1, 11, 89, 49]))
if __name__ == '__main__':
    folder = Path(sys.argv[1])
    for i in sys.argv[2:] or MODELS:
        lines = (folder / (i + '.hard')).read_text().splitlines()
        assert len(lines) == EXPECTED[i]
        assert check_hard(i, [literal_eval(l) for l in lines]) == len(lines)
