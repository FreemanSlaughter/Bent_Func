"""Finish all 728 phase masks at w=656. Run with bash verify_finish656.sh."""
from collections import Counter
import ctypes as ct
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np

import check_high656hi as H
import check_joint656hi as J
import check_linsys656 as L
from check_last624e import rows

HERE = Path(__file__).resolve().parent


def recover(n, g, x, r, slopes, groups):
    """Recover *all* members of a surviving group, including earlier larger e."""
    d, k, *terms = map(int, Path('gen' + n + '.in').read_text().split())
    X = np.arange(2048)
    q = sum(((X & v) == v).astype(int) for v in terms[:k]) % 2
    for z, (i, j) in enumerate(zip(*np.tril_indices(11, -1))):
        if (g >> z) & 1:
            q ^= (X >> i) & (X >> j) & 1
    t = abs(H.wh(1 - 2*q))
    assert not np.any(t % 16)
    f = tuple(sorted(Counter(map(int, t[t != 0] // 16)).items(), reverse=True))
    # The unused coordinates occur last. Bits 45 to 54 couple coordinate ten.
    b, e = H.budget((f, g < 1 << 45))
    keep = (e >= min(v for _, v in groups)) & (b <= max(j for j, _ in groups)) & (e < 768)
    b, e = b[keep], e[keep]
    Y = H.floors(x, r, e, slopes)
    for cap, lim in groups:
        i, = np.flatnonzero((b == cap) & (e == lim))
        l = i
        while l and np.array_equal(Y[:, l-1], Y[:, i]):
            l -= 1
        for j in range(l, i+1):
            yield int(b[j]), int(e[j]), Y[:, i]


def directions(d, g, top):
    out = {}
    for z in range(1, 1 << (11-d)):
        v = 0
        for i in range(d, 11):
            if z >> (i-d) & 1:
                for j in range(11):
                    a, b = max(i, j), min(i, j)
                    if i != j and g >> (a*(a-1)//2+b) & 1:
                        v ^= 1 << j
        if not 0 < v < 1 << d:
            continue
        a, t = H.rk3(top, d, v)
        mu = 112 if a == 6 and t == 0 else 128 if a >= 7 and t == 0 else 96 if a >= 5 else 64
        out[v] = (mu, z << (d-3))
    assert set(out) == set(H.fac(g, d))
    return out


def compare(g, x, r, d, top, masks, slopes, cap):
    options = directions(d, g, top)
    cuts = np.argsort(-(r == 3).sum(1), kind='stable')
    longer = []
    for i in cuts:
        if not slopes[i]:
            continue
        mu, h = max(options[v] for v in masks[i] if v in options)
        assert mu == slopes[i]
        assert all((h & row).bit_count() % 2 == 0 for p in x[i] for row in rows(int(p)))
        p = np.ascontiguousarray(x[i], np.int32)
        w = (ct.c_int*4)()
        lib.quick(ct.c_void_p(p.ctypes.data), mu, w)
        if min(w) > cap:
            return 'direct'
        if min(w[1], w[2]) > cap:
            longer.append((p, mu, h))
    for p, mu, h in longer:
        need = ct.c_int()
        if lib.stationary(ct.c_void_p(p.ctypes.data), mu, h, cap, ct.byref(need)) > cap:
            return 'stationary'
    if cap < 576:
        for i in cuts:
            p = np.ascontiguousarray(x[i], np.int32)
            if lib.small_cap(ct.c_void_p(p.ctypes.data), cap):
                print('  all volumes', g, 'cut', int(i), 'cap', cap, flush=True)
                return 'volumes'
    raise AssertionError((g, cap))


def run(n, t, pooldata):
    d = len(t).bit_length()-1
    assert len(t) == 1 << d
    terms = H.anf(t)
    path = Path('gen' + n + '.in')
    with path.open('w') as f:
        print(d, len(terms), *terms, file=f)
    with path.open() as src, open('c' + n, 'w') as dst:
        subprocess.run(['./cuts'], stdin=src, stdout=dst, stderr=subprocess.PIPE, check=True)
    d, A, get, top = H.prepare(n)
    masks = H.masks(n, d)
    pool = H.Pool(A, pooldata)
    inc = A.sum(0).max()
    counts = Counter()
    for line in H.LEFT.read_text().splitlines():
        name, s, *pairs = line.split()
        if name != n:
            continue
        g = int(s)
        x = get(g)
        r = H.sj.ranks(x)
        slopes = H.slopes(d, g, top, masks)
        groups = [tuple(map(int, s.split(':'))) for s in pairs]
        counts['masks'] += 1
        counts['ends'] += len(groups)
        caps = []
        for b, e, y in recover(n, g, x, r, slopes, groups):
            counts['steps'] += 1
            if y.max() > b or y.sum() > b*inc or pool.certified(b, y):
                counts['incidence'] += 1
            elif b < 16 and L.excluded(n, g, x, r, e):
                # The linear system of linsys656.md.  The period test J.period is not used, since its
                # join routine once formed integer sums of the direction vectors, see high640.md.
                counts['linear'] += 1
            else:
                caps.append(e)
        if caps:
            counts[compare(g, x, r, d, top, masks, slopes, max(caps))] += 1
            counts['closed'] += len(caps)
    assert counts['steps'] == counts['incidence'] + counts['linear'] + counts['closed']
    assert pool.used.all()
    print(n, dict(sorted(counts.items())), 'rows', int(pool.used.sum()), '/', len(pooldata), flush=True)
    return counts


if __name__ == '__main__':
    assert __debug__
    os.chdir(sys.argv[1])
    lib = ct.CDLL('./finish.so')
    assert lib.setup() == 200787
    lib.quick.restype = None
    stored = json.loads((HERE / 'finish656.json').read_text())
    total = Counter()
    for n, t in H.cls.models():
        if n != 'b0':
            total.update(run(n, t, stored[n]))
    assert (total['masks'], total['ends'], total['steps']) == (728, 1231, 9269)
    print('Total', dict(sorted(total.items())))
    print('No phase mask remains in t0, t1, t2 or t3 at weight 656.')
