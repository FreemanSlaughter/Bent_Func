# Checker for top9_odd2.md (odd spectra in degree nine: empty nine-flats and c=94).
# Work in progress. Not refereed.
#
# Run:  python3 -B check_top9_odd2.py      (imports nothing from the repository)
#
# Part A  tests, on random cubics with odd spectrum and rank Xi in {4,6}, the restriction formula
#         RT_Q(r)(y) = 4 sum_lambda (-1)^lambda(eps,delta) h(y+lambda) for random affine nine-flats Q,
#         the sign product (-1)^Xi(a,u) over each class y+<a,u>, and the sum of squares 2^18 over classes.
# Part B  recomputes the first comparison of upper712.md at k=2 and k=3 over the full finite domains,
#         its pointwise slacks, the price of rho=1, and the closed forms of the spectral slack.
# Part C  computes the least slack of a four-point class with signed sum 32m, m=1..4, by a dynamic
#         program and by brute force over all signed four-tuples, and the resulting price of an empty
#         nine-flat.
# Part D  does the Parseval count for c=94 with the hyperplane bounds, with negative controls.
# Part E  lists the cases (k, w, D, c) at the top and applies the criterion of the note.
import itertools, time
from fractions import Fraction as Fr
from math import lcm
import numpy as np

if not __debug__:
    raise RuntimeError('assertions required')

n = 11
NPTS = 1 << n
PTS = np.arange(NPTS, dtype=np.int64)
BITS = ((PTS[:, None] >> np.arange(n)) & 1).astype(np.int64)


def parity(a):
    """parity of the bit count of each entry of an int64 array (no uint8 counters)"""
    a = np.asarray(a, dtype=np.int64).copy()
    p = np.zeros_like(a)
    while np.any(a):
        p ^= a & 1
        a >>= 1
    return p


def fwht(a):
    a = np.array(a, dtype=np.int64).copy()
    h = 1
    while h < len(a):
        a = a.reshape(-1, 2 * h)
        x = a[:, :h].copy(); y = a[:, h:].copy()
        a[:, :h] = x + y; a[:, h:] = x - y
        a = a.reshape(-1); h *= 2
    return a


def rank2(rows):
    piv = {}
    for r in rows:
        r = int(r)
        while r:
            hb = r.bit_length() - 1
            if hb in piv:
                r ^= piv[hb]
            else:
                piv[hb] = r
                break
    return len(piv)


# ---------------------------------------------------------------- Part A
def random_odd_cubic(rng):
    triples = list(itertools.combinations(range(n), 3))
    pairs = list(itertools.combinations(range(n), 2))
    q = np.zeros(NPTS, dtype=np.int64)
    for i in rng.choice(len(triples), rng.integers(4, 30), replace=False):
        a, b, c = triples[i]; q ^= BITS[:, a] & BITS[:, b] & BITS[:, c]
    for i in rng.choice(len(pairs), rng.integers(0, 30), replace=False):
        a, b = pairs[i]; q ^= BITS[:, a] & BITS[:, b]
    for i in range(n):
        if rng.random() < 0.5:
            q ^= BITS[:, i]
    r = 1 - 2 * q
    hr = fwht(r)
    if not np.all(hr % 32 == 16):
        return None
    h = hr // 16
    chi = np.where(h % 4 == 1, 1, -1)
    assert np.all((h - chi) % 4 == 0)
    xi = (1 - chi * chi[0]) // 2
    rows = []
    for i in range(n):
        row = 0
        for j in range(n):
            if i != j and (xi[(1 << i) ^ (1 << j)] ^ xi[1 << i] ^ xi[1 << j] ^ xi[0]):
                row |= 1 << j
        rows.append(row)
    return r, h, chi, rows


def Xi_pair(rows, a, u):
    s = 0
    for i in range(n):
        if (a >> i) & 1:
            s ^= bin(rows[i] & u).count('1') & 1
    return s


def part_A(rng):
    print('Part A: the restricted transform of a nine-flat as a signed sum of four values of h')
    need = {2: 12, 3: 12}
    got = {2: 0, 3: 0}
    nflat = 0; npos = 0; nneg = 0; ctrl = 0
    tries = 0
    while any(got[k] < need[k] for k in need):
        tries += 1
        assert tries < 100000
        res = random_odd_cubic(rng)
        if res is None:
            continue
        r, h, chi, rows = res
        k = rank2(rows) // 2
        if k not in need or got[k] >= need[k]:
            continue
        got[k] += 1
        for trial in range(6):
            while True:
                a = int(rng.integers(1, NPTS)); u = int(rng.integers(1, NPTS))
                if a != u:
                    break
            eps = int(rng.integers(0, 2)); dlt = int(rng.integers(0, 2))
            inQ = (parity(PTS & a) == eps) & (parity(PTS & u) == dlt)
            assert int(inQ.sum()) == 512
            RT = fwht(r * inQ)                       # RT_Q(r)(y) for every y, computed directly
            lam = [(0, 0), (a, eps), (u, dlt), (a ^ u, eps ^ dlt)]
            S = sum((1 - 2 * c) * h[PTS ^ l] for l, c in lam)   # signed sum over the class y+<a,u>
            assert np.all(RT == 4 * S)
            # RT_Q(r) is constant up to sign on classes, and the classes carry 2^18 = 512^2 in squares
            assert np.all(np.abs(RT[PTS ^ a]) == np.abs(RT)) and np.all(np.abs(RT[PTS ^ u]) == np.abs(RT))
            assert int(np.sum(RT * RT)) == 4 * 512 * 512
            assert int(np.sum(S * S)) == 4 * 16384
            # the product of chi over each class is (-1)^Xi(a,u)
            xau = Xi_pair(rows, a, u)
            prod = chi * chi[PTS ^ a] * chi[PTS ^ u] * chi[PTS ^ a ^ u]
            assert np.all(prod == 1 - 2 * xau)
            # with product +1 the signed sums are 0 mod 4, with product -1 they are 2 mod 4
            assert np.all(S % 4 == (0 if xau == 0 else 2))
            npos += (xau == 0); nneg += (xau == 1); nflat += 1
        # negative control: the wrong sign on one term breaks the formula
        lam_bad = [(0, 0), (a, 1 - eps), (u, dlt), (a ^ u, eps ^ dlt)]
        S_bad = sum((1 - 2 * c) * h[PTS ^ l] for l, c in lam_bad)
        if not np.all(RT == 4 * S_bad):
            ctrl += 1
    assert ctrl == sum(need.values())
    assert npos > 0 and nneg > 0
    print('  %d cubics of rank 4 and %d of rank 6 with odd spectrum, %d random nine-flats (%d with Xi(a,u)=0,'
          ' %d with Xi(a,u)=1): formula, sign product and squares exact (%d tries)'
          % (got[2], got[3], nflat, npos, nneg, tries))
    print('  control: changing one sign of the class sum breaks the formula in all %d cubics' % ctrl)


# ---------------------------------------------------------------- Part B
# The certificate rows of upper712.md (odd spectrum), one table used everywhere below.
def odd_coefficients(k):
    if k <= 2:
        r = 2 ** k
        return [-Fr(9, 8), Fr(3, 56), Fr(1, 56), -Fr(1, 56), -Fr(1, 28),
                -Fr(60, 7 * r), Fr(1, 28 * r), -Fr(1, 7 * r), Fr(6, 7)]
    assert k == 3
    return [-Fr(99, 92), Fr(31, 1288), Fr(11, 644), -Fr(29, 1288), -Fr(11, 322),
            -Fr(32, 161), Fr(1, 5152), -Fr(1, 161), Fr(132, 161)]


RHO = (-7, -3, 1, 5, 9)
TDOM = tuple(range(-127, 126, 4))            # t = h chi is odd, 1 mod 4, |t| <= 127
assert len(TDOM) == 64 and all(t % 4 == 1 for t in TDOM)


class Comparison:
    """The first comparison of upper712.md at rank 2k, scaled to integers."""
    def __init__(self, k):
        self.k = k
        self.R = 2 ** k
        a = odd_coefficients(k)
        self.scale = lcm(*(x.denominator for x in a))
        self.z = [int(x * self.scale) for x in a]
        assert all(Fr(zi, self.scale) == ai for zi, ai in zip(self.z, a))
        z = self.z; R = self.R
        # frequency side: dot with (1,0,rho^2,0,rho,|s|,128s,4s rho,[rho=-3 or 5]) is at most 0
        self.fslack = {(rho, s): -(z[0] + z[2] * rho * rho + z[4] * rho + z[5] * abs(s) + z[6] * 128 * s
                                   + z[7] * 4 * s * rho + z[8] * int(rho in (-3, 5)))
                       for rho in RHO for s in (-1, 0, 1)}
        # spectral side: dot with (0,1,-128|j|,t^2,-4tj,0,-Rt,-Rj,0) is at most -2|j|
        self.sslack = {(t, j): -2 * self.scale * abs(j) - (z[1] - 128 * abs(j) * z[2] + z[3] * t * t
                                                          - 4 * t * j * z[4] - R * t * z[6] - R * j * z[7])
                       for t in TDOM for j in (-1, 0, 1)}
        assert len(self.fslack) == 15 and len(self.sslack) == 192
        assert min(self.fslack.values()) == 0 and min(self.sslack.values()) == 0
        # summing the two rows with the identities gives scale*D + z8*c <= cap
        self.cap = -2048 * self.scale - 2048 * (z[0] + z[1]) - 16384 * z[3] - R * R * z[5]
        assert z[8] > 0
        self.free = sorted(s for s, v in self.sslack.items() if v == 0)
        self.rho1 = min(self.fslack[(1, s)] for s in (-1, 0, 1))
        self.tcost = {t: min(self.sslack[(t, j)] for j in (-1, 0, 1)) for t in TDOM}

    def slack(self, D, c):
        return self.cap - self.scale * D - self.z[8] * c


def part_B():
    print('Part B: the first comparison of upper712.md at k=2 and k=3')
    cmp = {k: Comparison(k) for k in (2, 3)}
    c2, c3 = cmp[2], cmp[3]
    assert (c2.scale, c2.cap, c2.z[8]) == (112, 52992, 96)
    assert (c3.scale, c3.cap, c3.z[8]) == (5152, 2514944, 4224)
    assert c3.cap == 78592 * 32 and 161 * 32 == 5152 and 132 * 32 == 4224   # 161D+132c<=78592
    # closed forms of the spectral slack at k=3 (times 5152)
    for t in TDOM:
        assert c3.sslack[(t, 0)] == 4 * (t - 1) * (29 * t + 31)
        assert c3.sslack[(t, 1)] == 116 * (t - 1) * (t - 5)
        assert c3.sslack[(t, -1)] == 4 * (t + 3) * (29 * t + 91)
    assert c3.free == [(-3, -1), (1, 0), (1, 1), (5, 1)]
    assert c2.free == [(-7, -1), (-3, -1), (-3, 0), (1, 0), (1, 1), (5, 1)]
    assert max(abs(t) for t, _ in c3.free) == 5 and max(abs(t) for t, _ in c2.free) == 7
    assert c3.rho1 == 5632 and c2.rho1 == 128
    assert min(v for v in c3.sslack.values() if v > 0) == 896
    assert min(v for v in c2.sslack.values() if v > 0) == 64
    for k in (2, 3):
        c = cmp[k]
        print('  k=%d: %d*D + %d*c <= %d; free spectral states %s; a position with rho=1 costs at least %d'
              % (k, c.scale, c.z[8], c.cap, c.free, c.rho1))
    print('  k=3 spectral slack times 5152: 4(t-1)(29t+31), 116(t-1)(t-5), 4(t+3)(29t+91) for j=0,1,-1')
    # negative control: raising the coefficient of c by one unit breaks the frequency inequality
    for k in (2, 3):
        c = cmp[k]
        bad = [c.fslack[(rho, s)] - int(rho in (-3, 5)) for rho in RHO for s in (-1, 0, 1)]
        assert min(bad) < 0
    print('  control: the coefficient of c cannot be raised by one unit at either k')
    return cmp


# ---------------------------------------------------------------- Part C
def class_costs_dp(cmp):
    """least sum of tcost over four values t_i and signs with sum of sign*t equal to S"""
    dp = {0: 0}
    for _ in range(4):
        nd = {}
        for s0, c0 in dp.items():
            for t in TDOM:
                for sg in (1, -1):
                    s1 = s0 + sg * t; c1 = c0 + cmp.tcost[t]
                    if nd.get(s1, None) is None or nd[s1] > c1:
                        nd[s1] = c1
        dp = nd
    return {m: dp[32 * m] for m in (1, 2, 3, 4)}


def class_costs_brute(cmp):
    """independent check: all 128^4 signed four-tuples, vectorized over the last three entries"""
    vals = []; cost = []
    for t in TDOM:
        for sg in (1, -1):
            vals.append(sg * t); cost.append(cmp.tcost[t])
    vals = np.array(vals, dtype=np.int64); cost = np.array(cost, dtype=np.int64)
    assert len(set(vals.tolist())) == 128          # every odd number in [-127,127] exactly once
    V3 = (vals[:, None, None] + vals[None, :, None] + vals[None, None, :]).reshape(-1)
    C3 = (cost[:, None, None] + cost[None, :, None] + cost[None, None, :]).reshape(-1)
    best = {m: None for m in (1, 2, 3, 4)}
    count = 0
    for v1, c1 in zip(vals.tolist(), cost.tolist()):
        S = v1 + V3; C = c1 + C3
        count += len(S)
        for m in (1, 2, 3, 4):
            sel = C[S == 32 * m]
            if sel.size:
                b = int(sel.min())
                if best[m] is None or b < best[m]:
                    best[m] = b
    assert count == 128 ** 4
    return best


def part_C(cmp):
    print('Part C: least slack of a class of four spectral positions with |S| = 32m')
    out = {}
    for k in (3, 2):
        c = cmp[k]
        dp = class_costs_dp(c)
        bf = class_costs_brute(c)
        assert dp == bf, (dp, bf)
        ratio = min(Fr(v, m * m) for m, v in dp.items())
        out[k] = (dp, ratio)
        print('  k=%d: f(32m) for m=1..4: %s (dynamic program = brute force over 128^4 signed tuples);'
              ' least f/m^2 = %s, so an empty nine-flat costs at least 16*%s = %s'
              % (k, [dp[m] for m in (1, 2, 3, 4)], ratio, ratio, 16 * ratio))
    assert out[3][0] == {1: 11008, 2: 77568, 3: 203520, 4: 388864} and out[3][1] == 11008
    assert out[2][0] == {1: 64, 2: 960, 3: 2880, 4: 5824} and out[2][1] == 64
    # with free states only, no class reaches |S|=32
    for k in (2, 3):
        fr = sorted({t for t, _ in cmp[k].free})
        best = max(abs(sum(s * t for s, t in zip(sg, ts)))
                   for ts in itertools.product(fr, repeat=4) for sg in itertools.product((1, -1), repeat=4))
        assert best < 32
        print('  k=%d: with free states only the largest |S| is %d < 32' % (k, best))
    # negative control: if the restricted transform were only divisible by 64 (S in 16Z), free states
    # would suffice at k=3: S=16 costs nothing.
    fr3 = sorted({t for t, _ in cmp[3].free})
    assert any(abs(sum(s * t for s, t in zip(sg, ts))) == 16
               for ts in itertools.product(fr3, repeat=4) for sg in itertools.product((1, -1), repeat=4))
    print('  control: with S only in 16Z the class S=16 is free at k=3, so divisibility by 128 is essential')
    return out


# ---------------------------------------------------------------- Part D
def parseval_bound(k, c, m):
    """largest possible sum of F(a)^2 over all a, with |F| at most c-2m at radical normals (both sides of
    every hyperplane carry at least m points), at most c-80 at nonradical ones, and at most c-88 at all but
    3(4^k-1) nonradical normals (the exceptional ones of upper712.md)."""
    nrad = 2 ** (11 - 2 * k) - 1
    nnon = 2048 - 2 ** (11 - 2 * k)
    nexc = 3 * (4 ** k - 1)
    assert nexc <= nnon
    def top(b):             # largest magnitude at most b that is congruent to c mod 4
        b = min(b, c)
        while (b - c) % 4:
            b -= 1
        return b
    return c * c + nrad * top(c - 2 * m) ** 2 + nexc * top(c - 80) ** 2 + (nnon - nexc) * top(c - 88) ** 2


def part_D():
    print('Part D: Parseval count at c=94')
    c = 94
    assert c % 4 == 2 and (c - 80) % 4 == 2 and (c - 88) % 4 == 2
    # k=3 with the Gram bound (22), Kasami-Tokura (32) and the 36-point lemma (38)
    vals = {m: parseval_bound(3, c, m) for m in (22, 32, 38)}
    assert vals == {22: 189152, 32: 139552, 38: 121696}
    assert all(v < 2048 * c for v in vals.values())
    print('  k=3: 2048c = %d > %s for hyperplane bounds 22, 32, 38' % (2048 * c, list(vals.values())))
    v2 = {m: parseval_bound(2, c, m) for m in (32, 34, 38)}
    assert v2 == {32: 199456, 34: 171008, 38: 126304}
    assert v2[38] < 2048 * c and v2[34] < 2048 * c and v2[32] > 2048 * c
    print('  k=2: 2048c = %d > %d with the bound 38 (and > %d with 34), but < %d with 32'
          % (2048 * c, v2[38], v2[34], v2[32]))
    # controls
    assert parseval_bound(3, c, 20) > 2048 * c          # the old bound 16 or 20 is not enough
    assert parseval_bound(3, c, 16) == 200576 + 189 * (196 - 36)
    nonexc = 94 ** 2 + 31 * 62 ** 2 + 2016 * 36
    assert nonexc == 200576                               # the number quoted in upper712.md's discussion
    no_exc_count = 94 ** 2 + 31 * 50 ** 2 + 2016 * 14 ** 2
    assert no_exc_count > 2048 * c                         # the exceptional count is essential
    print('  controls: bound 20 gives %d, the old radical bound gives %d without exceptional normals,'
          ' and dropping the count of exceptional normals gives %d, all above %d'
          % (parseval_bound(3, c, 20), nonexc, no_exc_count, 2048 * c))
    # c=98 is not excluded by this count, even with the 36-point lemma
    assert parseval_bound(3, 98, 38) > 2048 * 98 and parseval_bound(2, 98, 38) > 2048 * 98
    print('  c=98: %d and %d exceed 2048c=%d at k=3 and k=2, so the count says nothing there'
          % (parseval_bound(3, 98, 38), parseval_bound(2, 98, 38), 2048 * 98))


# ---------------------------------------------------------------- Part E
def least_D(w, k):
    lo = Fr(1) + Fr(7 * w, 16) + Fr(3 * (2 * k + 2), 4)
    return int(-(-lo // 4) * 4)


def part_E(cmp, costs):
    print('Part E: the cases at the top')
    hyper = {3: 22, 2: 38}            # hyperplane bound used in Part D for each k
    results = {}
    for k, weights in ((3, (912, 904, 896)), (2, (880, 872, 864))):
        cm = cmp[k]
        empty_price = 16 * costs[k][1]
        for w in weights:
            D0 = least_D(w, k)
            rows = []
            for c in range(94, 200, 4):
                for D in range(D0, 2000, 4):
                    sl = cm.slack(D, c)
                    if sl < 0:
                        break
                    z1max = sl // cm.rho1
                    excluded = (c == 94 and z1max <= 7 and empty_price > sl
                                and parseval_bound(k, c, hyper[k]) < 2048 * c)
                    rows.append((D, c, sl, z1max, excluded))
            results[(k, w)] = rows
            left = [(D, c) for D, c, _, _, ex in rows if not ex]
            print('  k=%d w=%d (D>=%d): %s; open: %s' % (k, w, D0,
                  ', '.join('(%d,%d) slack %d z1<=%d%s' % (D, c, sl, z, ' excluded' if ex else '')
                            for D, c, sl, z, ex in rows), left))
    # the assertions that the note quotes
    assert [(D, c) for D, c, *_ in results[(3, 912)]] == [(408, 94)]
    assert all(ex for *_, ex in results[(3, 912)])
    assert [(D, c) for D, c, *_, ex in results[(3, 904)] if not ex] == [(404, 98), (404, 102)]
    assert [(D, c) for D, c, *_ in results[(2, 880)]] == [(392, 94)] and results[(2, 880)][0][4]
    assert [(D, c) for D, c, *_, ex in results[(2, 872)] if not ex] == [(388, 98)]
    assert cmp[3].slack(408, 94) == 15872 and cmp[3].slack(404, 94) == 36480
    assert cmp[2].slack(392, 94) == 64 and cmp[2].slack(388, 94) == 512
    # the criterion holds for c=94 exactly when D>=404 (k=3) and D>=384 (k=2)
    for k, Dmin in ((3, 404), (2, 384)):
        cm = cmp[k]
        for D in range(300, 480, 4):
            sl = cm.slack(D, 94)
            if sl < 0:
                continue
            ok = sl // cm.rho1 <= 7 and 16 * costs[k][1] > sl
            assert ok == (D >= Dmin), (k, D)
        print('  k=%d, c=94: the price of an empty nine-flat exceeds the slack and z1<=7 exactly when D>=%d' % (k, Dmin))
    # negative control: at k=3, D=400, c=94 the slack allows z1=10, so the criterion fails there
    assert cmp[3].slack(400, 94) // cmp[3].rho1 == 10
    print('  control: at k=3, D=400, c=94 up to ten positions with rho=1 are affordable, so the test is not applied')
    assert [(D, c) for D, c, *_, ex in results[(2, 864)] if not ex] == [(384, 98), (388, 98), (384, 102)]
    assert [(D, c) for D, c, *_, ex in results[(3, 896)] if not ex and c == 94] == [(400, 94)]


# ---------------------------------------------------------------- Part F
def decompositions(total, items):
    """all multisets (as sorted tuples of labels) of the given (label, cost) items with costs summing
    exactly to total; items with cost 0 or above total are ignored"""
    items = sorted((c, l) for l, c in items if 0 < c <= total)
    out = []
    def rec(i, left, acc):
        if left == 0:
            out.append(tuple(acc)); return
        if i == len(items):
            return
        c, l = items[i]
        for m in range(left // c + 1):
            rec(i + 1, left - m * c, acc + [l] * m)
    rec(0, total, [])
    return out


def part_F(cmp):
    import json, os
    print('Part F: the pair (D,c)=(404,102) at k=3 and w=904')
    c3 = cmp[3]
    lam = c3.slack(404, 102)
    assert lam == 2688
    # frequency states on W (s != 0) and off W (s = 0), and spectral states, each with its slack
    items = [(('W', rho, s), v) for (rho, s), v in c3.fslack.items() if s != 0]
    items += [(('off', rho, 0), v) for (rho, s), v in c3.fslack.items() if s == 0]
    items += [(('spec', t, j), v) for (t, j), v in c3.sslack.items()]
    # on W the slack is 512|x| with |x| = |rho-1+8s|/4 unless rho=1
    for (rho, s), v in c3.fslack.items():
        if s != 0 and rho != 1:
            assert v == 512 * abs(rho - 1 + 8 * s) // 4
    dec = decompositions(lam, items)
    assert len(dec) == 2
    for d in dec:
        assert all(l[0] == 'spec' for l in d)          # no frequency state pays, so x=0 on W and z1=0
    print('  total slack 2688 splits in exactly %d ways, %s, none with a frequency item, so L1=0 and z1=0'
          % (len(dec), [tuple(c3.sslack[(l[1], l[2])] for l in d) for d in dec]))
    # negative control: at (404,98) the slack 19584 allows W items
    dec98 = decompositions(c3.slack(404, 98), [it for it in items if it[1] <= 4000])
    assert any(any(l[0] == 'W' for l in d) for d in dec98)
    print('  control: at (404,98) the slack 19584 has %d splits into items below 4000, some with W items' % len(dec98))
    # the certificate k3a of top9_odd.md (class (a), any L1), stored exactly and verified by check_top9_odd.py
    here = os.path.dirname(os.path.abspath(__file__))
    certs = json.load(open(os.path.join(here, 'top9_odd_certs.json')))
    k3a = [c for c in certs if c['name'] == 'k3a'][0]
    assert k3a['k'] == 3 and k3a['classes'] == [[32, 0, 64]] and k3a['lam_hi'] is None
    assert k3a['eCmin'] == 0 and k3a['eZmin'] == 0 and k3a['lam_lo'] == 0
    K = Fr(*k3a['K']); ac = Fr(*k3a['ac'])
    assert ac > 0 and ac == Fr(k3a['a']['c'], k3a['Q'])
    Dmax = K - 102 * ac
    assert Dmax < 394.43 and Dmax < 404
    print('  certificate k3a: D + %s c <= %s, so D <= %.5f at c=102' % (ac, K, float(Dmax)))
    # ρ=1 on W costs 6656, quoted in the note
    assert c3.fslack[(1, 1)] == c3.fslack[(1, -1)] == 6656 and c3.fslack[(1, 0)] == 5632
    return K, ac


# ---------------------------------------------------------------- Part G
def span_list(gens):
    S = [0]
    for g in gens:
        S = S + [s ^ g for s in S]
    return S


def part_G1(rng):
    """the identities behind the count over h, tested exactly on random sets C and random V"""
    print('Part G1: the identities of the count over h, on random sets and random subspaces')
    ntest = 0
    for trial in range(60):
        k = int(rng.integers(1, 6))
        while True:
            gens = [int(x) for x in rng.integers(1, NPTS, size=2 * k)]
            V = span_list(gens)
            if len(set(V)) == 4 ** k:
                break
        U = [u for u in range(NPTS) if all(bin(u & g).count('1') % 2 == 0 for g in gens)]
        assert len(U) == 2 ** (11 - 2 * k)
        c = int(rng.integers(20, 200))
        C = np.zeros(NPTS, dtype=np.int64); C[rng.choice(NPTS, c, replace=False)] = 1
        F = fwht(C)
        assert int(np.sum(F * F)) == 2048 * c
        label = -np.ones(NPTS, dtype=np.int64); cnt = 0
        for x in range(NPTS):
            if label[x] < 0:
                label[np.array([x ^ v for v in V])] = cnt; cnt += 1
        assert cnt == len(U)
        nd = np.bincount(label, weights=C, minlength=cnt).astype(np.int64)
        N2 = int(np.sum(nd * nd))
        assert int(np.sum(F[U] ** 2)) == len(U) * N2                    # Parseval along U
        hs = [h for h in V if h]
        m = [int(np.sum(C ^ C[PTS ^ h])) // 2 for h in hs]               # pairs {x,x+h} meeting C once
        assert sum(m) == 4 ** k * c - N2
        off = np.ones(NPTS, dtype=bool); off[U] = False
        assert int(np.sum(F[off] ** 2)) == len(U) * sum(m)
        # the weight of the derivative on a side P of a normal a, with a.h=0
        a = int(rng.integers(1, NPTS)); eps = int(rng.integers(0, 2))
        h = hs[int(rng.integers(0, len(hs)))]
        if bin(a & h).count('1') % 2:
            continue
        inP = (parity(PTS & a) == eps).astype(np.int64)
        CP = C * inP
        FP = fwht(CP)                      # each character of P appears twice, as u and u+a
        wt = int(np.sum((CP ^ CP[PTS ^ h]) * inP))
        sel = parity(PTS & h) == 1
        assert 2 * int(np.sum(FP[sel] ** 2)) == 1024 * wt
        ntest += 1
    # negative control: the identity for sum m_h fails with |V| replaced by |V|-1
    assert sum(m) != (4 ** k - 1) * c - N2
    print('  60 random (C, V) with 1<=k<=5: Parseval along U, sum_h m_h = 4^k c - N2, the nonradical mass'
          ' = |U| sum_h m_h, and the derivative weight on a side (%d cases) are exact' % ntest)


def hcount_options(k, c):
    """per nonzero h in V, by the least side weight l of a normal in its fibre: (l, bound on Phi(h), bound
    on m_h).  At most three normals of a fibre have a side of weight <= 42 (upper712.md, k<=3)."""
    U = 2 ** (11 - 2 * k)
    assert c - 88 >= 0
    out = []
    for l in range(40, c // 2 + 1, 2):
        mmax = min(c, (l - 40) ** 2 + (c - l))
        if l <= 42:
            phi = 3 * (c - 2 * l) ** 2 + (U - 3) * (c - 88) ** 2
        else:
            phi = U * (c - 2 * l) ** 2
        out.append((l, phi, mmax))
    return out


def hcount_M(k, c, hyper):
    """lower bound for sum_h m_h when every hyperplane carries at least `hyper` points of C"""
    U = 2 ** (11 - 2 * k)
    R = c - 2 * hyper
    N2max = (c * c + (U - 1) * R * R) // U
    return 4 ** k * c - N2max, N2max


def hcount_dp(k, c, hyper):
    """exact: largest sum of (Phi(h) - |U| m_h) over all choices per h, with sum m_h >= M (m_h even)"""
    U = 2 ** (11 - 2 * k); H = 4 ** k - 1
    M, _ = hcount_M(k, c, hyper)
    opts = hcount_options(k, c)
    best = {0: 0}
    for _ in range(H):
        nb = {}
        for sm, val in best.items():
            for l, phi, mmax in opts:
                for m in range(0, mmax + 1, 2):
                    key = min(sm + m, M); v = val + phi - U * m
                    if nb.get(key, None) is None or nb[key] < v:
                        nb[key] = v
        best = nb
    return best.get(M, None)


def hcount_by_counts(k, c, hyper):
    """independent: feasible iff some numbers n_l of h per option give sum n_l mmax_l >= M' and
    sum n_l phi_l >= |U| M', where M' is M rounded up to even (every m_h is even)"""
    U = 2 ** (11 - 2 * k); H = 4 ** k - 1
    M, _ = hcount_M(k, c, hyper)
    M += M % 2
    opts = hcount_options(k, c)
    found = False
    def rec(i, left, sm, sp):
        nonlocal found
        if found:
            return
        if i == len(opts) - 1:
            l, phi, mmax = opts[i]
            if sm + left * mmax >= M and sp + left * phi >= U * M:
                found = True
            return
        l, phi, mmax = opts[i]
        for n_ in range(left + 1):
            rec(i + 1, left - n_, sm + n_ * mmax, sp + n_ * phi)
    rec(0, H, 0, 0)
    return found


def part_G2():
    print('Part G2: the count over h at c=98')
    results = {}
    for k, hyper, mu in ((3, 32, 108), (3, 38, 108), (2, 40, 400)):
        U = 2 ** (11 - 2 * k); H = 4 ** k - 1
        c = 98
        M, N2max = hcount_M(k, c, hyper)
        opts = hcount_options(k, c)
        # the multiplier certificate: sum_h (Phi(h) + mu m_h) = (|U|+mu) sum_h m_h >= (|U|+mu) M,
        # while each h contributes at most max_l (phi_l + mu mmax_l)
        per_h = max(phi + mu * mmax for l, phi, mmax in opts)
        lhs = H * per_h; rhs = (U + mu) * M
        assert lhs < rhs
        dp = hcount_dp(k, c, hyper)
        assert dp is None or dp < 0
        assert not hcount_by_counts(k, c, hyper)
        results[(k, hyper)] = (M, N2max, per_h, lhs, rhs, dp)
        print('  k=%d, hyperplanes >= %d: N2 <= %d, sum m_h >= %d; options (l, Phi, m) %s;'
              ' with mu=%d each h gives at most %d, total %d < %d. Exact program: best surplus %s < 0'
              % (k, hyper, N2max, M, opts, mu, per_h, lhs, rhs, dp))
    assert results[(3, 32)][:5] == (4852, 1420, 10760, 677880, 679280)
    assert results[(2, 40)][:5] == (1172, 396, 40800, 612000, 618816)
    assert results[(3, 32)][5] == -2816
    # negative controls: the count does not close with weaker hyperplane bounds, nor at c=102
    for k, c, hyper in ((3, 98, 30), (2, 98, 38), (3, 102, 38), (2, 102, 40)):
        dp = hcount_dp(k, c, hyper)
        assert dp is not None and dp >= 0 and hcount_by_counts(k, c, hyper)
    print('  controls: feasible at k=3 with hyperplanes >= 30, at k=2 with >= 38, and at c=102 with'
          ' >= 38 (k=3) and >= 40 (k=2), so none of these is claimed')
    return results


if __name__ == '__main__':
    t0 = time.time()
    rng = np.random.default_rng(20270103)
    part_A(rng)
    cmp = part_B()
    costs = part_C(cmp)
    part_D()
    part_E(cmp, costs)
    part_F(cmp)
    print('all checks passed in %.0f s' % (time.time() - t0))
