"""Disjoint-triples models on seven and eight bits. See smalltriples640.md."""
from collections import Counter
from functools import cache
from pathlib import Path
import io
import json
import subprocess
import sys

import numpy as np
import check_nine608hi as H
from check_nine624e import J
from check_last624e import rows
from check_triples640 import model

CUT_COUNT = [255, 321, 283, 294, 174, 118, 0, 143, 100]
COVER = [
    (160764, 113216, 113216, 1949, 0),
    (11634, 7933, 7906, 432, 88),
    (65868, 45748, 45709, 1505, 51),
    (3997, 2901, 2839, 247, 25),
    (83102, 63165, 61584, 4501, 181),
    (720063, 532516, 522311, 247574, 3003),
    (),
    (252618, 188445, 182603, 69283, 1226),
    (2228442, 1626915, 1599810, 817861, 7918)
]


def header(t, n):
    x = np.arange(1 << n)
    a = t.copy()
    for j in range(n):
        m = x[x >> j & 1 == 1]
        a[m] ^= a[m ^ (1 << j)]
    terms = list(np.flatnonzero(a))
    gens = []
    for h in x[1:]:
        z = H.wh(t ^ t[h ^ x])
        assert z[0] > 0
        for m in np.flatnonzero(abs(z) == z[0])[1:]:
            gens.append((int(h), int(m)))
    src = [n, len(terms), *terms, len(gens), *sum(map(list, gens), []), 0]
    return ' '.join(map(str, src)) + '\n'


@cache
def budget(f):
    hs = np.cumsum([16*x for x, n in f for _ in range(n)] + [0]*2048)
    d = np.arange(282, 1002, 2)
    e = hs[1023+d//2]//32 - 128 - 4*d
    assert np.all(np.diff(e) <= 0) and e[-1] < 0 and e[0] < 3*384
    last = np.searchsorted(-e, -3*H.C, side='right') - 1
    return 4*(1+2*last)//3


def phases(i, t, gen):
    n = 7 if i < 3 else 8
    core = t[:1 << n]
    assert np.array_equal(model(i), np.tile(core, 1 << (11-n)))
    result = subprocess.run([gen], input=header(core, n), capture_output=True,
                            text=True, check=True)
    assert tuple(map(int, result.stderr.splitlines()[-1].split()[2:])) == COVER[i][:2]
    for line in io.StringIO(result.stdout):
        a, b, _ = line.split(':')
        k, g, *v = map(int, a.split())
        if n == 7:
            # Move a coupled bit into position 7, or split a pair if required.
            if v:
                g ^= v.pop(0) << 21
            elif k == 2:
                k, v = 1, [128]
        assert len(v)+2*k <= 3
        f = tuple(tuple(map(int, z.split('.'))) for z in b.split())
        yield f, g, k, v


def screen(i, t, L, A, w, gen, exe):
    src = io.StringIO()
    print(len(L), (w @ A).max(), file=src)
    for (b, D, Z), wt in zip(L, w):
        def polar(h):
            return sum((t[h] ^ t[h ^ b[a]] ^ t[h ^ b[e]] ^ t[h ^ b[a] ^ b[e]])
                       << (a*(a-1)//2+e) for a in range(5) for e in range(a))
        print(wt, *b[:5], *map(polar, D), file=src)
    print(len(H.C), len(H.sj.weights), *H.sj.weights, file=src)
    for row in H.sj.mn:
        print(*row, file=src)
    spect = {}
    data = io.StringIO()
    count = 0
    for f, g, k, v in phases(i, t, gen):
        count += 1
        if budget(f)[0] < 0:
            continue
        h = spect.setdefault(f, len(spect))
        print(h, g, k, *(v+[0]*(3-len(v))), file=data)
    assert count == COVER[i][1] and len(spect) <= 1024
    print(len(spect), file=src)
    for f in spect:
        print(*budget(f), file=src)
    result = subprocess.run([exe], input=src.getvalue()+data.getvalue(),
                            capture_output=True, text=True, check=True)
    counts = tuple(map(int, result.stderr.split()))
    assert counts == COVER[i][2:]
    print('Model and phase counts', i, *COVER[i], flush=True)
    F = list(spect)
    for line in result.stdout.splitlines():
        u, g, k, v1, v2, v3, lo, hi = map(int, line.split())
        yield F[u], g, k, (v1, v2, v3), lo, hi


def greedy(A, y, b):
    # Prove impossibility by a nonnegative integer combination.
    pick = np.zeros(len(A), int)
    mult = np.zeros(A.shape[1], int)
    use = 0
    for _ in range(160):
        if mult.max() >= 40:
            break
        z = A @ (1 << mult)
        i = np.argmin(np.where(y > 0, 100*z//np.maximum(1, y), 2**62))
        pick[i] += 1
        use += y[i]
        mult += A[i]
        if use > b*mult.max():
            assert pick @ y > b*(pick @ A).max()
            return True
    return False


@cache
def rad(p):
    # Row space in reduced form uniquely determines the radical.
    basis = [0]*8
    for r in rows(p):
        for a in reversed(basis):
            r = min(r, r ^ a)
        if r:
            basis = [min(a, a ^ r) for a in basis]
            basis[r.bit_length()-1] = r
    assert sum(a != 0 for a in basis) == 6
    return tuple(basis)


def check(i, t, L, A, w, records):
    U = np.array([b for b, D, z in L])
    z0 = np.array([D for b, D, z in L])[:, :, None]
    z1 = U[:, None, :] ^ z0
    z2 = z1[:, :, H.I] ^ U[:, None, H.J]
    M = (w @ A).max()
    count = Counter()
    for f, g, k, v, lo, hi in records:
        q = H.phase(t, g, k, v)
        a = q[z1]
        p = (a[:, :, H.I] ^ a[:, :, H.J] ^ q[z2] ^ q[z0]).dot(1 << np.arange(28))
        r = H.sj.ranks(p)
        if i >= 3 and any(H.excludes(p[j], min(158, hi)) for j in np.argsort(-r.sum(1))):
            lo = max(lo, 160)
        if lo > hi:
            count['low'] += 1
            continue
        assert f == ((4, 1024),) and k == 0
        assert Counter(abs(H.wh(1-2*q))) == {0: 1024, 64: 1024}
        if not v[2]:
            assert np.array_equal(q[:1024], q[1024:])
            b = np.arange(206)
            e = (6168-30*b)//9
            count['unused'] += 1
        else:
            d = np.arange(282, 448, 2)
            b = 4*(d-281)//3
            e = 1920-4*d
            count['full'] += 1
        ok = e >= 3*lo
        b, e = b[ok], e[ok]
        y = np.array([J(int(z))[e-144] for z in (9**r).sum(1)])

        def keep(b, e, y):
            ok = (b >= y.max(0)) & (b*M >= w @ y)
            return b[ok], e[ok], y[:, ok]

        b, e, y = keep(b, e, y)
        if not len(e):
            count['first'] += 1
            continue
        t3 = (r == 3).all(1)
        if v[2]:
            V = H.sj.span(list(v))[1:]
            assert 0 not in V
            Z = np.any([np.all(np.bitwise_count(U[:, :5] & z) % 2 == 0, 1) for z in V], 0)
            y[t3 & Z] = np.maximum(np.where(e < 624, 24, 16), y[t3 & Z])
        b, e, y = keep(b, e, y)
        if not len(e):
            count['derivative'] += 1
            continue
        m = np.array([max(Counter(map(rad, map(int, row))).values()) for row in p[t3]])
        y[t3] = np.where((e < 576) & (e < 3*(224-12*m[:, None])),
                         np.maximum(32, y[t3]), y[t3])
        b, e, y = keep(b, e, y)
        if not len(e):
            count['radicals'] += 1
            continue
        last = None
        failed = []
        for j in range(len(e)-1, -1, -1):
            if last is not None and (y[:, j] == last).all():
                continue
            last = y[:, j]
            if not greedy(A, last, b[j]):
                failed.append((int(b[j]), int(e[j])))
            count['certs'] += 1
        if failed:
            print('fail', i, g, k, *v, lo, hi, failed[:10], flush=True)
            count['fail'] += 1
        else:
            count['passed'] += 1
    print('Section tests', i, count, flush=True)
    H.sj.div.cache_clear()
    H.sj.rk.cache_clear()
    H.sj.half.cache_clear()
    rad.cache_clear()
    rows.cache_clear()
    return count


def main(gen, exe):
    inc = json.loads(Path(__file__).with_name('smalltriples640.json').read_text())
    for i in [0, 1, 2, 3, 4, 5, 7, 8]:
        t = model(i)[:256]
        L = list(H.cuts(t))
        assert len(L) == CUT_COUNT[i]
        A = np.zeros((len(L), 256), int)
        for j, (_, _, z) in enumerate(L):
            A[j, z] = 1
        w = np.array(inc[str(i)], int)
        assert w.shape == (len(L),) and w.min() >= 0 and 0 < w.max() <= 256
        assert (w @ A).max() <= 1026
        counts = check(i, t, L, A, w, screen(i, t, L, A, w, gen, exe))
        assert not counts['fail']


if __name__ == '__main__':
    main(*sys.argv[1:])
