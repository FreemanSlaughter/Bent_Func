"""Phase calculations for the five classes at weight 656 with minimum section at least 224.
See high656hi.md.  Adapted from check_high640.py.  Needs NumPy 2+.

    python3 check_high656hi.py WORKDIR [--generate]

WORKDIR must contain the compiled programs phase, cuts, and pair.so (see verify_656hi.sh).
With --generate the multipliers and the list of remaining records are recomputed with SciPy
and written next to this file.  Without it both files are read and checked in integers.
"""
import sys, os, subprocess, json
import ctypes as ct
from pathlib import Path
from functools import cache
from collections import Counter, defaultdict

import numpy as np

from check_high640 import par, span, Search, anf, wh, rank, masks, fac, rk3, phases, flag
from check_last624e import counts
import check_nine624e as E
import check_nine576j as sj
import check_class656hi as cls

HERE = Path(__file__).resolve().parent
CERTS = HERE / 'high656hi.json'
LEFT = HERE / 'high656hi_survivors.txt'
W = 656
BASIC = 7 * W // 16                     # 287
START = BASIC + 1                       # least even d0, since z0 >= 1
UNIT = 100000
FLAGS = {'t3': 73}                      # invariant coordinates x1, y1, u of the ten-bit core
assert 16 * BASIC == 7 * W and START % 2 == 0


def prepare(n):
    d, r, *a = map(int, Path(f'gen{n}.in').read_text().split())
    X = np.arange(2048)
    T = sum(((X & v) == v).astype(int) for v in a[:r]) % 2
    assert T.sum() == W
    R = np.loadtxt(f'c{n}', int, ndmin=2)
    A = []; bases = []; pts = []
    for a_, b_, c_, i in R:
        h = par(X & a_) + 2 * par(X & b_) + 4 * par(X & c_)
        assert not T[h == i].any()
        A.append(h[:1 << d] == i)
        u = []
        for j in np.flatnonzero(h == 0):
            if j not in span(u):
                u.append(int(j))
        bases.append(u)
        pts.append([np.flatnonzero(h == z)[0] for z in range(8)])
    U = np.array(bases); D = np.array(pts)
    I, J = np.tril_indices(8, -1)
    p0 = D[:, :, None]; p1 = p0 ^ U[:, None, :]; p2 = p1[:, :, I] ^ U[:, None, J]

    def pol(q):
        h = q[p1]
        return (h[:, :, I] ^ h[:, :, J] ^ q[p2] ^ q[p0]).dot(1 << np.arange(28))
    P = pol(T)
    M = np.zeros((len(A), 56), np.int32)
    for j, (a_, b_) in enumerate(zip(*np.tril_indices(11, -1))):
        M[:, j] = (((U[:, I] >> a_ & U[:, J] >> b_) ^ (U[:, J] >> a_ & U[:, I] >> b_)) & 1).dot(1 << np.arange(28))

    def get(g):
        g = np.array(g, dtype=np.int64)
        if g.ndim == 0:
            return P ^ np.bitwise_xor.reduce(M * ((g >> np.arange(56)) & 1), 1)[:, None]
        F = np.empty((len(g), len(A)), np.int32)
        p = P.astype(np.int32)
        lib.go(len(g), len(A), *[ct.c_void_p(y.ctypes.data) for y in (g, M, p, F)])
        return F
    top = [v for v in a[:r] if v.bit_count() == 3]
    return d, np.array(A, int), get, top


@cache
def budget(free):
    """Pairs (largest b, largest e) for each even d0, or for each even b in the bent case."""
    f, u = free
    hs = np.cumsum([16 * x for x, y in f for j in range(y)] + [0] * 2048)
    d = np.arange(START, 1002, 2)
    e = hs[1023 + d // 2] // 32 - 128 - 4 * d
    b = 4 * (d - START) // 3
    if f == ((4, 1024),) and u:
        b = np.arange(0, 280, 2)
        e = np.minimum(1920 - 4 * START - 3 * b, (17368 - 40 * BASIC - 30 * b) // 9)
    assert e[-1] < 144 and e.max() <= 1000 and np.all(np.diff(e) <= 0)
    ok = e >= 144
    return b[ok], e[ok]


def test(p, h, hi):
    r = np.ascontiguousarray(p[np.argsort(-h)], np.int32)
    return lib.test(ct.c_void_p(r.ctypes.data), len(h), hi)


def one(n):
    """Individual and pair comparisons, as in check_high640.one."""
    d, A, get, top = prepare(n)
    f = defaultdict(list)
    for g, z in phases(n, d):
        f[z].append(g)
    out = []
    Ff = np.empty((9 ** 5, 857), np.int16)
    for i in np.arange(9 ** 5):
        r = [i // 9 ** j % 9 for j in range(5)]
        if sum(r) != 8:
            continue
        M = np.array(r) @ E.Y
        Ff[i] = np.array(sj.weights + [999])[np.vstack([M[:, None] <= np.arange(144, 1001), np.ones((1, 857), bool)]).argmax(0)]
    inc = A.sum(0).max()
    for z, gs in f.items():
        b, e = budget(z)
        F = get(gs)
        for hh, gg in zip(F, gs):
            H, m = np.unique(hh, return_counts=True)
            y = Ff[H[:, None], e - 144]
            ok = (b >= y.max(0)) & (inc * b >= m @ y)
            if not ok.any():
                continue
            hi = int(e[np.argmax(ok)])
            lo = test(get(gg), hh, hi)
            if lo > hi:
                continue
            out.append((gg, z, hi, int(lo)))
    return d, A, get, top, out, sum(map(len, f.values()))


INDEP = {3: 32, 2: 16, 1: 0, 0: 0}
DEP = {3: 44, 2: 32, 1: 32, 0: 32}


@cache
def zero_cost(ranks, mu):
    """Least odd weight on a coupled cut whose inactive even word vanishes."""
    n = len(ranks)
    best = 10 ** 9
    for D in range(1, 1 << n):
        dep = sum(DEP[ranks[i]] for i in range(n) if D >> i & 1)
        ind = sum(INDEP[ranks[i]] for i in range(n) if not D >> i & 1)
        best = min(best, max(mu, dep) + ind)
    return best


assert zero_cost((3,) * 8, 64) == 2 * 44 + 6 * 32 and zero_cost((2,) * 8, 128) == 128 + 4 * 16
assert zero_cost((1, 2, 2, 2, 2, 2, 2, 3), 128) == 188 and zero_cost((0,) * 8, 64) == 64
assert zero_cost((2,) * 7 + (3,), 128) == 204


class Pool:
    """Nonnegative integer multipliers shared by all records of one model."""

    def __init__(self, A, rows):
        self.A = A
        self.cap = 2048 // A.shape[1]
        self.P = np.zeros((0, len(A)), np.int64)
        self.phi = np.zeros(0, np.int64)
        self.used = np.zeros(0, bool)
        for row in rows:
            p = np.zeros(len(A), np.int64)
            for i, j in row:
                assert 0 <= i < len(A) and 0 < j <= 1000 * UNIT
                p[i] = j
            self.add(p)

    def add(self, p):
        self.P = np.vstack([self.P, p])
        self.phi = np.r_[self.phi, self.cap * np.maximum(p @ self.A - UNIT, 0).sum()]
        self.used = np.r_[self.used, False]

    def certified(self, b, y):
        """Some row p has p.y - cap*sum(max(0,(pA)_i-UNIT)) > UNIT*b, so more than b points."""
        if not len(self.P):
            return False
        good = self.P @ y.astype(np.int64) - self.phi > UNIT * int(b)
        if good.any():
            self.used[np.argmax(good)] = True
            return True
        return False

    def solve(self, b, y):
        from scipy.optimize import linprog
        val = linprog(np.ones(self.A.shape[1]), -self.A, -y, bounds=(0, self.cap))
        if not val.success or val.fun <= b + 1e-5:
            return False
        p = np.rint(-val.ineqlin.marginals * UNIT).astype(np.int64)
        assert (p >= 0).all()
        self.add(p)
        return self.certified(b, y)

    def rows(self):
        return [[[int(i), int(p[i])] for i in np.flatnonzero(p)] for p, u in zip(self.P, self.used) if u]


def pool_controls():
    """The multiplier test on two systems with known optimum.  It must certify below the
    optimum and must fail at the optimum."""
    A = np.zeros((3, 512), int)
    for i in range(3):
        A[i, 64 * i:64 * i + 64] = 1          # three disjoint flats, floors 16, 24, 32
    y = np.array([16, 24, 32])
    pool = Pool(A, [[[0, UNIT], [1, UNIT], [2, UNIT]]])
    assert pool.certified(71, y) and not pool.certified(72, y)
    A[1] = A[0]                                # two equal flats and a third
    pool = Pool(A, [[[0, UNIT], [1, UNIT], [2, UNIT]], [[1, UNIT], [2, UNIT]]])
    assert pool.certified(55, y) and not pool.certified(56, y)
    assert pool.used.tolist() == [False, True]
    for v in (-1, 0):                          # a negative or empty multiplier is refused
        try:
            Pool(A, [[[0, v]]])
        except AssertionError:
            continue
        raise SystemExit("multiplier control failed")


countcached = cache(counts)


def slopes(d, g, top, MK):
    """The projected derivative bound of every cut, zero for a cut that is not coupled."""
    m = sorted(set(fac(g, d)))
    # every coupled free direction has a nonzero projected derivative
    for v in m:
        ctr = Counter(a | 1 << i for a in top for i in range(d) if v >> i & 1 and not a >> i & 1)
        assert any(u % 2 for u in ctr.values())
    Z = {v: rk3(top, d, v) for v in m}
    M = {v: 112 if a == 6 and t == 0 else 128 if a >= 7 and t == 0 else 96 if a >= 5 else 64
         for v, (a, t) in Z.items()}
    return [max([0] + [M[u] for u in row if u in M]) for row in MK]


def floors(x, r, e, mu):
    """Floors for the inactive weight of every cut at the caps e, all below 768."""
    assert e.max() < 768
    Y = np.array([E.J(int(t))[e - 144] for t in (9 ** r).sum(1)])
    for j in np.flatnonzero(np.all(r == 3, 1)):
        a, h = countcached(tuple(map(int, x[j])))
        if mu[j]:
            l = min(24 * k + max(32 * (8 - k), mu[j]) for k in range(h + 1))
            f = min(224, min(16 * (a - k) + 28 * (8 - a - i) + max(32 * k + 40 * i, mu[j])
                             for k in range(a + 1) for i in range(9 - a)))
            Y[j] = np.maximum(Y[j], np.select([e >= 3 * l, e >= 3 * f, e >= 576], [16, 24, 28], default=32))
        Y[j] = np.maximum(Y[j], np.select([e >= 3 * (256 - 8 * h), e >= 3 * (224 - 12 * a), e >= 576], [16, 24, 28], default=32))
    for j in np.flatnonzero(np.array(mu) > 0):
        assert r[j].max() <= 3
        zc = zero_cost(tuple(sorted(map(int, r[j]))), mu[j])
        Y[j] = np.maximum(Y[j], np.where(e < 3 * zc, 16, 0))
    return Y


def prove(n, rows):
    d, A, get, top, out, gs = one(n)
    pool = Pool(A, rows)
    MK = masks(n, d)
    inc = A.sum(0).max()
    cnt = Counter()
    left = []
    pending = []
    for g, z, hi, lo in out:
        x = get(g); r = sj.ranks(x)
        b, e = budget(z)
        ok = (e >= lo) & (e <= hi)
        b, e = b[ok], e[ok]
        assert np.all(np.diff(b) >= 0) and np.all(np.diff(e) <= 0)
        all6 = np.all(r == 3, 1)
        mu = slopes(d, g, top, MK)
        coupled = np.array(mu) > 0
        if e.max() >= 768:
            # no inactive point, eight rigid words, and a coupled direction
            assert b[e >= 768].max() < 16 and e.max() < 804 and (coupled & all6).any(), (n, g)
            cnt['high'] += 1
            b, e = b[e < 768], e[e < 768]
            if not len(e):
                continue
        Y = floors(x, r, e, mu)
        for i in range(len(e)):
            if i + 1 < len(e) and np.array_equal(Y[:, i], Y[:, i + 1]):
                continue                    # the larger b with the same floors is tested
            y = Y[:, i]
            if y.max() > b[i] or y.sum() > b[i] * inc:
                cnt['direct'] += 1
            elif pool.certified(b[i], y) or (building and pool.solve(b[i], y)):
                cnt['certified'] += 1
            else:
                pending.append((int(g), int(b[i]), int(e[i]), y.copy()))
    # a later multiplier may settle an earlier pair
    for g, bi, ei, y in pending:
        if pool.certified(bi, y):
            cnt['certified'] += 1
        elif left and left[-1][1] == g:
            left[-1][2].append((bi, ei))
        else:
            left.append((n, g, [(bi, ei)]))
    print("Tests", n, "cuts", len(A), "cover", gs, "after pairs", len(out), "high", cnt['high'],
          "direct", cnt['direct'], "certified", cnt['certified'], "multipliers", int(pool.used.sum()),
          "records left", len(left), flush=True)
    return pool.rows(), left


def write_model(n, t):
    S = Search(t)
    V, o = S.solve(t, True)
    assert 2048 * t.sum() == W * len(t) and max(i.bit_count() for i in anf(t)) == 3
    assert rank([int(j) for j in np.flatnonzero(wh(1 - 2 * t))]) == S.d
    print("Model", n, S.d, o, anf(t), flush=True)
    with open('gen' + n + '.in', 'w') as f:
        print(S.d, len(anf(t)), *anf(t), len(V), *sum(map(list, V), []), 0, file=f)


def show(left):
    return ["%s %d %s" % (n, g, " ".join("%d:%d" % be for be in bad)) for n, g, bad in left]


if __name__ == '__main__':
    os.chdir(sys.argv[1])
    building = '--generate' in sys.argv
    stored = {} if building else json.loads(CERTS.read_text())
    lib = ct.CDLL("./pair.so"); lib.setup()
    pool_controls()
    names = []
    for n, t in cls.models():
        names.append(n)
        write_model(n, t)
    certs = {}
    left = []
    for n in names:
        for kind, argv in [('p', ['./phase', str(FLAGS.get(n) or flag(n))]), ('c', ['./cuts'])]:
            with open('gen' + n + '.in') as src, open(kind + n, 'w') as dst:
                result = subprocess.run(argv, stdin=src, stdout=dst, stderr=subprocess.PIPE, text=True, check=True)
                if kind == 'p':
                    print("Cover", n, result.stderr.splitlines()[-1], flush=True)
        certs[n], rest = prove(n, stored.get(n, []))
        left += rest
    lines = show(left)
    if building:
        CERTS.write_text(json.dumps(certs, separators=(',', ':')))
        LEFT.write_text("".join(s + "\n" for s in lines))
    else:
        assert all(len(certs[n]) == len(stored[n]) for n in names)      # no idle multiplier
        assert lines == LEFT.read_text().splitlines()
    per = Counter(n for n, g, bad in left)
    print("Multipliers", sum(map(len, certs.values())))
    print("Records left by model", {n: per[n] for n in names}, "budget pairs", sum(len(bad) for n, g, bad in left))
    assert per['b0'] == 0
    print("The boundary class b0 is excluded")
