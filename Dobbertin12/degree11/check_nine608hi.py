"""Coverage and exact section tests for the two disjoint-triples models at 608."""
from collections import Counter
from functools import cache
import io
import subprocess
import sys

import numpy as np

from check_planes448 import wh
import check_nine576j as sj

C = np.arange(48, 384, 2)
I, J = np.tril_indices(8, -1)


def model(i):
    x = np.arange(256)
    t = (x % 8 == 0) ^ ((x // 8) % 8 == 0)
    q = x >> 7 & (1 ^ x ^ (x >> 3)) & 1
    if i:
        q ^= (1 ^ (x >> 1)) & (1 ^ (x >> 4)) & 1
    t = t ^ (q & (x >> 6))
    assert t.sum() == 76
    assert Counter(8*abs(wh(1-2*t)[1:])) == dict(zip(
        (64, 192, 320), ((216, 21, 18), (192, 57, 6))[i]))
    return t


def phases(t, exe):
    x = np.arange(256)
    a = t.copy()
    for j in range(8):
        m = x[x >> j & 1 == 1]
        a[m] ^= a[m ^ (1 << j)]
    terms = list(np.flatnonzero(a))
    gens = []
    for h in x[1:]:
        z = wh(t ^ t[h ^ x])
        assert z[0] > 0
        for m in np.flatnonzero(abs(z) == z[0])[1:]:
            gens.append((int(h), int(m)))
    src = [8, len(terms), *terms, len(gens), *sum(map(list, gens), []), 0]
    result = subprocess.run([exe], input=' '.join(map(str, src)) + '\n',
                            text=True, capture_output=True, check=True)
    print(result.stderr.splitlines()[-1], flush=True)
    for line in io.StringIO(result.stdout):
        a, b, _ = line.split(':')
        k, g, *v = map(int, a.split())
        f = tuple(tuple(map(int, z.split('.'))) for z in b.split())
        yield f, g, k, v


@cache
def budget(f):
    hs = np.cumsum([16*x for x, n in f for _ in range(n)] + [0]*2048)
    d = np.arange(268, 1002, 2)
    bound = hs[1023+d//2]//32 - 128 - 4*d
    assert np.all(np.diff(bound) <= 0) and bound[-1] < 0 and bound[0] < 3*384
    last = np.searchsorted(-bound, -3*C, side='right') - 1
    return (4*(268+2*last-267))//3


def cuts(t):
    z = np.arange(8)
    ns = np.array([w for b, w in sj.spaces(3, 256)])
    assert len(ns) == 97155
    H = 1 - 2*(np.bitwise_count(z[:, None] & z).astype(int) % 2)
    for w in ns[np.min(wh(t)[ns] @ H, axis=1) == 0].tolist():
        U = [j for j in range(256) if all(not (j & k).bit_count() % 2 for k in w)]
        cs = list(sj.cosets(U, 256))
        zeros = [c for c in cs if not any(t[c])]
        assert len(zeros) == 1
        b = []
        for a in U:
            if a not in sj.span(b):
                b.append(a)
        assert len(b) == 5
        yield b+[256, 512, 1024], [c[0] for c in cs], zeros[0]


def incidence(i, A):
    deg = A.sum(0)
    w = []
    for row in A:
        d = deg[row == 1]
        if not i:
            w.append(14 if d.max() == 62 else 13)
        elif d.min() == 16:
            w.append(3)
        elif d.min() == 28 and np.count_nonzero(d == 45) == 24:
            w.append(4)
        else:
            w.append(0)
    w = np.array(w)
    assert Counter(w) == ({14: 117, 13: 216}, {4: 48, 3: 96, 0: 71})[i]
    assert (w @ A).max() == (832, 96)[i]
    return w


def screen(i, t, L, A, w, gen, exe):
    src = io.StringIO()
    print(len(L), (w @ A).max(), file=src)
    for (b, D, Z), wt in zip(L, w):
        def polar(h):
            return sum((t[h] ^ t[h ^ b[a]] ^ t[h ^ b[e]] ^ t[h ^ b[a] ^ b[e]])
                       << (a*(a-1)//2+e) for a in range(5) for e in range(a))
        print(wt, *b[:5], *map(polar, D), file=src)
    print(len(C), len(sj.weights), *sj.weights, file=src)
    for row in sj.mn:
        print(*row, file=src)
    spect = {}
    data = io.StringIO()
    count = 0
    for f, g, k, v in phases(t, gen):
        count += 1
        if budget(f)[0] < 0:
            continue
        h = spect.setdefault(f, len(spect))
        print(h, g, k, *(v+[0]*(3-len(v))), file=data)
    assert count == (5766, 188445)[i]
    print(len(spect), file=src)
    for f in spect:
        print(*budget(f), file=src)
    result = subprocess.run([exe], input=src.getvalue()+data.getvalue(),
                            capture_output=True, text=True, check=True)
    counts = tuple(map(int, result.stderr.split()))
    assert counts == ((5695, 914, 104), (187488, 84547, 1597))[i]
    print('Defect, incidence, distinct tops', *counts, flush=True)
    F = list(spect)
    for line in result.stdout.splitlines():
        u, g, k, v1, v2, v3, lo, hi = map(int, line.split())
        yield F[u], g, k, (v1, v2, v3), lo, hi


def phase(t, g, k, v):
    x = np.arange(2048)
    q = t[x % 256].copy()
    for j, (a, b) in enumerate(zip(I, J)):
        if g >> j & 1:
            q ^= x >> a & x >> b & 1
    for j, m in enumerate(v):
        if m:
            q ^= np.bitwise_count(x & m).astype(int) & (x >> (8+2*k+j)) & 1
    if k:
        q ^= x >> 8 & x >> 9 & 1
    return q


def excludes(row, m):
    G = list(map(sj.div, map(int, row)))
    for a in set(G):
        if sum(0 if a == b else 24 if sj.rk(a ^ b) > 4 else 16 for b in G) <= m:
            return False
    if m < 128:
        return True
    for z in range(1, 8):
        n = sum(sj.rk(G[j] ^ G[j ^ z], 2) > 12 for j in range(8) if j < j ^ z)
        if 128 + 8*n > m:
            return True
    return False


def cover(A, cost, limit):
    # Choose cuts by cost per total point price. Verify only the final integer sum.
    A = A[cost > 0]
    cost = cost[cost > 0]
    assert set(cost).issubset({16, 24, 38})
    use = np.zeros(len(A), int)
    mult = np.zeros(256, int)
    for _ in range(128):
        assert mult.max() < 47
        price = A @ (1 << mult)
        j = np.argmin((price*456)//cost)
        use[j] += 1
        mult += A[j]
        if use @ cost > limit*mult.max():
            assert use @ cost > limit*(use @ A).max()
            return
    raise AssertionError('no cover')


@cache
def floor_by_c(h):
    need = np.array([h//9**j % 9 for j in range(5)]) @ sj.mn
    assert need[-1] == 0
    return np.array(sj.weights)[(need[:, None] <= C).argmax(0)]


def final_tests(i, gen, exe):
    t = model(i)
    L = list(cuts(t))
    A = np.zeros((len(L), 256), int)
    for j, (_, _, z) in enumerate(L):
        A[j, z] = 1
    w = incidence(i, A)
    U = np.array([b for b, D, z in L])
    Z0 = np.array([D for b, D, z in L])[:, :, None]
    Z1 = U[:, None, :] ^ Z0
    Z2 = Z1[:, :, I] ^ U[:, None, J]
    cnt = Counter()
    for f, g, k, v, lo, hi in screen(i, t, L, A, w, gen, exe):
        q = phase(t, g, k, v)
        a = q[Z1]
        p = (a[:, :, I] ^ a[:, :, J] ^ q[Z2] ^ q[Z0]).dot(1 << np.arange(28))
        r = sj.ranks(p)
        order = np.argsort(-r.sum(1), kind='stable')
        if hi < 160:
            assert any(excludes(p[j], hi) for j in order)
            cnt['small'] += 1
            continue
        assert f == ((4, 1024),) and k == 0 and lo >= 112
        assert Counter(abs(wh(1-2*q))) == {0: 1024, 64: 1024}
        if not v[2]:
            cnt['unused'] += 1
            assert np.array_equal(q[:1024], q[1024:])
            cover(A, 24*np.all(r == 3, axis=1), 109)
            continue
        cnt['full'] += 1
        floor = np.array([floor_by_c(int(h)) for h in (9**r).sum(1)])
        b = budget(f)
        ok = (b >= floor.max(0)) & ((w @ A).max()*b >= w @ floor) & (C >= lo)
        assert set(C[ok & (C > 156)]).issubset({192, 194, 256})
        assert any(excludes(p[j], 156) for j in order)
        if ok[(192-48)//2] or ok[(194-48)//2]:
            cnt['middle'] += 1
            cover(A, 38*np.all(r == 4, axis=1) + 16*np.all(r == 3, axis=1), 92)
        assert 8*A[np.all(r == 4, axis=1)].min(0).sum() <= 8
    result = tuple(cnt[k] for k in ('small', 'unused', 'full', 'middle'))
    assert result == ((87, 2, 15, 0), (1544, 2, 51, 27))[i]
    print('Small cap, unused, full, middle test', *result, flush=True)


if __name__ == '__main__':
    for i in range(2):
        final_tests(i, *sys.argv[1:])
