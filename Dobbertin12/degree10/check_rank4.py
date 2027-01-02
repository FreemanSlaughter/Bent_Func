#!/usr/bin/env python3
"""Checks for rank4.md (degree ten, hyperbolic parity of polar rank four).

Coordinates: e = (a1, b1, a2, b2) = bits 0..3, z = bits 4..11,
Q = a1 b1 + a2 b2.  Every array is int64.
Run:  python3 check_rank4.py      (about ten seconds)
"""
import itertools
import sys
import numpy as np
from ranks10_lib import *

rng = np.random.default_rng(4100)


def say(*a):
    print(*a)
    sys.stdout.flush()


E4 = np.arange(16, dtype=np.int64)
eb = [(E4 >> i) & 1 for i in range(4)]
Q4 = (eb[0] & eb[1]) ^ (eb[2] & eb[3])
EV = [int(e) for e in E4 if Q4[e] == 0]
OD = [int(e) for e in E4 if Q4[e] == 1]
POP4 = POP[:16]
u, q = normal_form(2, "H")
Q = q & 1
G2 = gamma(2, 2)
A1B1 = BIT[0] * BIT[1]
EIDX = IDX & 15                                        # slice index of each point


def fmt(e):
    return "".join(str((e >> i) & 1) for i in range(4))


def lift4(v):
    """A function of e (length 16) as a function on F_2^12."""
    return np.array(v, dtype=np.int64)[EIDX]


def mono4(m):
    return np.array([1 if (e & m) == m else 0 for e in range(16)], dtype=np.int64)


def rows_to_rank(vectors):
    rows = []
    for v in vectors:
        r = 0
        for j in np.nonzero(np.array(v) & 1)[0]:
            r |= 1 << int(j)
        rows.append(r)
    return gf2_rank(rows)


# ------------------------------------------------------------ 1. four variables
say("1. the quadric Q = a1 b1 + a2 b2 on F_2^4")
assert len(EV) == 10 and len(OD) == 6
assert sorted(fmt(e) for e in OD) == sorted(["1100", "1110", "1101", "0011", "1011", "0111"])
for d, rk_ev, rk_od in ((3, 10, 6), (2, 10, 6), (1, 5, 5)):
    mons = [m for m in range(16) if POP4[m] <= d]
    assert rows_to_rank([mono4(m)[EV] for m in mons]) == rk_ev
    assert rows_to_rank([mono4(m)[OD] for m in mons]) == rk_od
qaff = [(Q4 * mono4(m)) & 1 for m in (0, 1, 2, 4, 8)]
assert rows_to_rank(qaff) == 5 and all(int(v[EV].sum()) == 0 and degree(v) <= 3 for v in qaff)
assert sum(1 for m in range(16) if POP4[m] <= 3) - 10 == 5      # kernel on Ev of degree <= 3 is Q Aff
assert sum(1 for m in range(16) if POP4[m] <= 2) - 10 == 1      # kernel of degree <= 2 is {0, Q}
say("   |Ev| = 10, |O| = 6, O =", [fmt(e) for e in OD])
say("   restriction to Ev: degree <= 3 onto with kernel Q Aff(e), degree <= 2 onto with kernel {0, Q}, degree <= 1 injective")
say("   restriction to O: degree <= 1 injective")


def quad_ext(values_on_ev):
    """The quadratic in e (as length-16 table) with given values on Ev and
    zero coefficient of a1 b1 (unique; the other extension adds Q)."""
    mons = [m for m in range(16) if POP4[m] <= 2 and m != 3]
    M = np.array([mono4(m)[EV] for m in mons], dtype=np.int64).T      # 10 x 10
    assert gf2_rank_matrix(M) == 10
    # solve M x = v over F_2 by elimination
    A = np.concatenate([M, np.array(values_on_ev, dtype=np.int64).reshape(-1, 1)], axis=1) % 2
    row = 0
    piv = []
    for col in range(10):
        p = next(r for r in range(row, 10) if A[r, col])
        A[[row, p]] = A[[p, row]]
        for r in range(10):
            if r != row and A[r, col]:
                A[r] ^= A[row]
        piv.append(col)
        row += 1
    x = A[:, 10]
    out = np.zeros(16, dtype=np.int64)
    for c, m in zip(x, mons):
        if c:
            out ^= mono4(m)
    assert (out[EV] == np.array(values_on_ev)).all() and degree(out) <= 2
    return out


KAPPA = {p: quad_ext([1 if e == p else 0 for e in EV]) for p in EV}

# ------------------------------------------------------------ 2. twelve variables
say("2. cubics vanishing on {Q = 0} in twelve variables")
zero_pts = np.nonzero(Q == 0)[0]
assert len(zero_pts) == 2560
mons = [m for m in range(N) if POP[m] <= 3]
assert len(mons) == 299
rows = []
for m in mons:
    vals = ((zero_pts & m) == m)
    r = 0
    for j in np.nonzero(vals)[0]:
        r |= 1 << int(j)
    rows.append(r)
rk = gf2_rank(rows)
gauge = [Q] + [Q * BIT[i] for i in range(12)]
assert all(degree(v) <= 3 and int(((1 - Q) * v).sum()) == 0 for v in gauge)
assert rows_to_rank(gauge) == 13 and rk == 299 - 13
say("   rank of the 299 monomials on the 2560 zeros of Q: %d = 299 - 13, and Q Aff has dimension 13" % rk)

# ------------------------------------------------------------ 3. ground state
say("3. Theorem A: the ground state T0 = 0")
D1 = G2 ^ A1B1
wq, t0, L1 = level1(Q, D1)
g = Q * (1 - 2 * D1)
assert (g == BIT[2] * BIT[3] - BIT[0] * BIT[1]).all()
assert (wq, t0, L1) == (1536, 0, 6144)
assert 2 * (L1 // 8) - wq == 0 and slack1(Q, D1) == -256
for _ in range(5):
    aff = int(rng.integers(0, 2))
    for i in range(12):
        if rng.integers(0, 2):
            aff = aff ^ BIT[i]
    assert level1(Q, D1 ^ (Q & aff)) == (1536, 0, 6144)
say("   D_1 = Gamma_2 + a1 b1: t0 = 0, g = a2 b2 - a1 b1, L = 6144, S <= 768, budget 2S - 1536 <= 0 < 64")
# negative control: a first digit with T0 = 0 outside the gauge class does not exist (rank above),
# and the test is not vacuous: it passes for the survivor of section 7
ell = BIT[0] ^ BIT[1] ^ BIT[2] ^ BIT[3]
beta4 = BIT[4] * BIT[5] ^ BIT[6] * BIT[7] ^ BIT[8] * BIT[9] ^ BIT[10] * BIT[11]

# ------------------------------------------------------------ 4. Lambda
say("4. joint L1 norms on subsets of O")


def lam(points):
    best = 0
    for signs in itertools.product((1, -1), repeat=len(points)):
        v = np.zeros(16, dtype=np.int64)
        for p, s in zip(points, signs):
            v[p] = s
        best = max(best, int(np.abs(fwht(v)).sum()))
    return best


LAM = {}
for m in range(1, 7):
    for sub in itertools.combinations(OD, m):
        LAM[frozenset(sub)] = lam(sub)
LAM[frozenset()] = 0
by_size = {m: sorted({v for s, v in LAM.items() if len(s) == m}) for m in range(1, 7)}
say("   values of Lambda by size of the subset:", by_size)
assert by_size[1] == [16] and by_size[2] == [16] and by_size[3] == [24] and by_size[4] == [24]
for sub in itertools.combinations(OD, 4):
    x = 0
    for p in sub:
        x ^= p
    assert x != 0                                      # no four points of O form a flat
two = max(LAM[s] + LAM[frozenset(OD) - s] for s in LAM)
say("   largest Lambda(O') + Lambda(O - O') over all splittings of O into two classes:", two)
assert two < 81 and max(by_size[6]) <= 40
assert all(LAM[s] <= 16 * len(s) ** 0.5 + 1e-9 for s in LAM)      # Cauchy-Schwarz


# ------------------------------------------------------------ helpers for sections 5 to 7
def class_bound(D1):
    """An upper bound for 8 S: group the odd slices by the support of their
    partial transforms and add, over the classes, the smaller of the L1 norm
    of the class (Lemma 4) and the trivial bound 72 * 256 per slice."""
    g = (Q * (1 - 2 * D1)).reshape(256, 16)
    gt = np.array([fwht(g[:, e]) for e in range(16)], dtype=np.int64)     # [e, zeta]
    classes = {}
    for e in OD:
        classes.setdefault(tuple(np.nonzero(gt[e])[0].tolist()), []).append(e)
    total = 0
    for supp, es in classes.items():
        l1 = 0
        for zeta in supp:
            v = np.zeros(16, dtype=np.int64)
            for e in es:
                v[e] = gt[e, zeta]
            l1 += int(np.abs(fwht(v)).sum())
        total += min(l1, 72 * 256 * len(es))
    assert total <= 72 * 1536
    return min(total, level1(Q, D1)[2])


def slack(D1):
    """Level-one slack 2 S_max - 1536 - 28 t0 - 64 with S_max from class_bound."""
    s4 = class_bound(D1) - 4 * 1536 - 112 * int(((1 - Q) * D1).sum()) - 256
    assert s4 % 4 == 0
    return s4 // 4


def zlin(s):
    """The linear function s.z of the z coordinates (s an 8-bit mask)."""
    return POP[(IDX >> 4) & s] & 1


def build(ell4, beta, slopes, const4):
    """D_1 = Gamma_2 + ell(e) beta(z) + s(e).z + const(e), where ell4 and const4
    are tables on F_2^4 and slopes is a list of sixteen 8-bit masks."""
    D1 = G2 ^ (lift4(ell4) & beta) ^ lift4(const4)
    for e in range(16):
        if slopes[e]:
            D1 = D1 ^ ((EIDX == e).astype(np.int64) & zlin(slopes[e]))
    return D1


def random_slopes(values_on_ev, v=0):
    """Slopes on all sixteen slices from their values on Ev: the coordinates
    are the quadratic extensions, plus the gauge shift v on the odd slices."""
    out = [0] * 16
    for bit in range(8):
        vals = [(values_on_ev[i] >> bit) & 1 for i in range(10)]
        ext = quad_ext(vals)
        for e in range(16):
            out[e] |= int(ext[e]) << bit
    for e in OD:
        out[e] ^= v
    return out


def random_cubic4():
    t = np.zeros(16, dtype=np.int64)
    for m in range(16):
        if POP4[m] <= 3 and rng.integers(0, 2):
            t ^= mono4(m)
    return t


# ------------------------------------------------------------ 5. affine slices
say("5. Theorem B, case ell = 0: all slices affine")
zero_beta = np.zeros(N, dtype=np.int64)
worst = None
count = 0
for e0 in EV:
    for kap in (0, 1):
        slopes = random_slopes([1 if e == e0 else 0 for e in EV])
        const = (mono4(3) ^ (KAPPA[e0] * kap)) & 1
        D1 = build(np.zeros(16, dtype=np.int64), zero_beta, slopes, const)
        assert degree(D1 ^ G2) <= 3
        t0 = int(((1 - Q) * D1).sum())
        assert t0 == 128
        assert len({slopes[e] for e in OD}) <= 2
        s = slack(D1)
        assert s < 0
        worst = s if worst is None else max(worst, s)
        count += 1
say("   the %d configurations with exactly one even slice not T-free: t0 = 128, largest slack %d" % (count, worst))
worst = None
for trial in range(300):
    nz = int(rng.integers(0, 4))
    vals = [0] * 10
    for i in rng.choice(10, size=nz, replace=False):
        vals[int(i)] = int(rng.integers(1, 256))
    if trial % 3 == 0:
        vals = [int(rng.integers(0, 256)) for _ in range(10)]
    slopes = random_slopes(vals, int(rng.integers(0, 256)))
    const = random_cubic4() if trial % 2 else (mono4(3) ^ (Q4 & random_cubic4() & 0))
    D1 = build(np.zeros(16, dtype=np.int64), zero_beta, slopes, const)
    assert degree(D1 ^ G2) <= 3
    s = slack(D1)
    assert s < 0
    worst = s if worst is None else max(worst, s)
say("   300 random affine configurations: largest slack %d" % worst)

# ------------------------------------------------------------ 6. pencils: structure
say("6. Theorem B, nonconstant ell: the thirty affine functions on F_2^4")
typeI, typeII = [], []
for lin in range(1, 16):
    for cst in (0, 1):
        l4 = (POP4[E4 & lin] & 1) ^ cst
        z_od = [e for e in OD if l4[e] == 0]
        z_ev = [e for e in EV if l4[e] == 0]
        assert (len(z_od), len(z_ev)) in ((2, 6), (4, 4))
        (typeI if len(z_od) == 2 else typeII).append(l4)
assert len(typeI) == 15 and len(typeII) == 15
for l4 in typeI:
    EA = [e for e in EV if l4[e] == 0]
    ER = [e for e in EV if l4[e] == 1]
    OA = [e for e in OD if l4[e] == 0]
    OR = [e for e in OD if l4[e] == 1]
    assert (len(EA), len(ER), len(OA), len(OR)) == (6, 4, 2, 4)
    # slopes vanishing on EA: s = sum_p kappa_p sigma_p + Q v.  (R1), (R2):
    for p in ER:
        assert KAPPA[p][OA[0]] == KAPPA[p][OA[1]]
    K = np.array([[KAPPA[p][o] ^ KAPPA[p][OA[0]] for p in ER] for o in OR], dtype=np.int64)
    assert sorted(K.sum(axis=1).tolist()) == [3, 3, 3, 3] and sorted(K.sum(axis=0).tolist()) == [3, 3, 3, 3]
    assert gf2_rank_matrix(K) == 4 or len({tuple(r) for r in K.tolist()}) == 4
    assert len({tuple(r) for r in (1 - K).tolist()}) == 4 and (1 - K).sum() == 4      # K = J - permutation
say("   15 of type I (ell = 0 on 6 even and 2 odd slices), 15 of type II (4 and 4)")
say("   type I, slopes zero on the six affine even slices: equal slopes on the two affine odd slices,")
say("   and the slopes on the four odd R-slices are the sums of three of the four even R-slopes, up to a common shift")

# quadratics on eight variables: weights and transforms
for h in range(1, 5):
    beta = np.zeros(256, dtype=np.int64)
    zi = np.arange(256, dtype=np.int64)
    for j in range(h):
        beta ^= ((zi >> (2 * j)) & 1) & ((zi >> (2 * j + 1)) & 1)
    umask = (1 << (2 * h)) - 1
    for s in range(256):
        lin = POP[zi & s] & 1
        w = int((beta ^ lin).sum())
        sp = fwht(1 - 2 * (beta ^ lin))
        supp = np.nonzero(sp)[0]
        if s & ~umask & 255:
            assert w == 128
        else:
            assert w in (128 - 2 ** (7 - h), 128 + 2 ** (7 - h))
        assert len(supp) == 4 ** h and (np.abs(sp[supp]) == 2 ** (8 - h)).all()
        assert {int(x) & ~umask & 255 for x in supp} == {s & ~umask & 255}
    # divided square: e_2 of the monomials of beta has fourth part sum_{j<j'} z z z z
    cnt = zeta_int(mobius_xor(beta))
    want = np.zeros(256, dtype=np.int64)
    for j in range(h):
        for jj in range(j + 1, h):
            want[(3 << (2 * j)) | (3 << (2 * jj))] = 1
    assert (top_part(e_sym(cnt, 2), 4) == want).all()
for _ in range(20):                                    # Pfaffian formula for a random polar form
    anf = np.zeros(256, dtype=np.int64)
    R = np.zeros((8, 8), dtype=np.int64)
    for i in range(8):
        for j in range(i + 1, 8):
            if rng.integers(0, 2):
                anf[(1 << i) | (1 << j)] = 1
                R[i, j] = R[j, i] = 1
    for i in range(8):
        anf[1 << i] = rng.integers(0, 2)
    phi = mobius_xor(anf)
    tp = top_part(e_sym(zeta_int(mobius_xor(phi)), 2), 4)
    for Nm in range(256):
        if POP[Nm] == 4:
            i, j, k2, l = [b for b in range(8) if (Nm >> b) & 1]
            pf = (R[i, j] * R[k2, l] + R[i, k2] * R[j, l] + R[i, l] * R[j, k2]) & 1
            assert tp[Nm] == pf


def gamma_of(R):
    """Coefficient vector (length 256) of Gamma(R) = sum Pf(R_N) z^N."""
    out = np.zeros(256, dtype=np.int64)
    for Nm in range(256):
        if POP[Nm] == 4:
            i, j, k2, l = [b for b in range(8) if (Nm >> b) & 1]
            out[Nm] = (R[i, j] * R[k2, l] + R[i, k2] * R[j, l] + R[i, l] * R[j, k2]) & 1
    return out


zi = np.arange(256, dtype=np.int64)
for _ in range(20):                                    # covariance of Gamma under z = L z'
    R = np.zeros((8, 8), dtype=np.int64)
    for i in range(8):
        for j in range(i + 1, 8):
            R[i, j] = R[j, i] = rng.integers(0, 2)
    L = random_invertible(rng, 8)
    Lz = np.zeros(256, dtype=np.int64)                 # the point L z' for each z'
    for i in range(8):
        row = sum(int(L[i, j]) << j for j in range(8))
        Lz |= (POP[zi & row] & 1) << i
    composed = mobius_xor(gamma_of(R))[Lz]             # the function Gamma(R) o L
    assert (top_part(composed, 4) == gamma_of((L.T @ R @ L) % 2)).all()
say("   quadratics of rank 2h on eight variables: weights, transform supports, and divided squares as stated")
say("   Gamma(R) o L = Gamma(L^T R L) modulo cubics on 20 random pairs")

# ------------------------------------------------------------ 7. pencils: accounting
say("7. Theorem B: the accounting")
m_low = {1: 0, 2: 16, 3: 32, 4: 46}                    # lower bounds for m(Gamma(R)), from check_ranks10.py section E
mD = 16                                                # m(D) >= 16 for a nonzero quartic form on eight variables
wmin = {h: 128 - 2 ** (7 - h) for h in range(1, 5)}
sl = {h: min(2304, 512 * 2 ** h) for h in range(1, 5)} # slice bound for an odd R-slice
say("   uniform polar: t0 >= 10 (128 - 2^(7-h)) =", [10 * wmin[h] for h in range(1, 5)], "against 930 and, for h = 1, budget 10752 < 17984")
assert all(10 * wmin[h] > 930 for h in (2, 3, 4)) and 2 * 6 * 1024 - 1536 < 28 * 640 + 64
for h in range(1, 5):                                  # type II
    cost = 6 * 28 * wmin[h] + 64
    budget = 2 * (2 * sl[h] + 4 * 512) - 1536
    assert budget < cost
    say("   type II, h=%d: cost >= %d > budget %d" % (h, cost, budget))
for h in range(1, 5):                                  # type I
    K = 4 * 28 * wmin[h] + 64
    B = 2 * (4 * sl[h] + 2 * 512) - 1536
    s0 = B - K
    # D nonzero: eight affine slices pay at least 48 m(D) each
    dn = s0 - 8 * 48 * mD
    if dn >= 0:
        assert h == 3
        # D different from Gamma(R): the four odd R-slices pay 48*16 each.  D = Gamma(R): m(D) >= 32.
        assert dn - 4 * 48 * 16 < 0 and s0 - 8 * 48 * m_low[3] < 0
    # D = 0
    s1 = s0 - 4 * 48 * m_low[h]
    line = "   type I, h=%d: cost %d, budget %d, slack %d, after D != 0: %d, D = 0: %d" % (h, K, B, s0, dn, s1)
    if s1 >= 0:
        assert 28 * 128 > s1                           # all six affine even slices are T-free
        s2 = s1 - 2 * (2 * 512 - 32 * 16)              # the affine odd pair shares its slope
        line += ", equal slopes on the affine odd pair: %d" % s2
        if s2 >= 0:
            step = 28 * (128 - wmin[h])                # an even R-slice of larger weight
            j = s2 // step
            assert j <= 2
            classes = max(sum(LAM[frozenset(OD[:1])] if sz == 1 else (16 if sz == 2 else 24) for sz in part)
                          for part in ((4,), (3, 1), (2, 2), (2, 1, 1)))
            drop = 2 * (4 * sl[h] - 2 ** (5 + h) * classes)
            if h == 1:
                assert j == 0
                drop = 2 * (4 * sl[h] - 2 ** (5 + h) * 24)
            s3 = s2 - drop
            line += ", at most %d heavier even R-slices, shared coset: %d" % (j, s3)
            assert s3 < 0
        else:
            assert s2 < 0
    say(line)

# two nonzero values A (six even and two odd slices, rank 2a) and B (four and four, rank 2b)
worst = None
for a in range(1, 5):
    for b in range(1, 5):
        cost = 28 * (6 * wmin[a] + 4 * wmin[b]) + 64
        budget = 2 * (2 * sl[a] + 4 * sl[b]) - 1536
        assert cost > budget
        worst = cost - budget if worst is None else min(worst, cost - budget)
say("   two nonzero values: cost exceeds budget for all 16 pairs of ranks, by at least %d" % worst)

# explicit members of the family: level-one slack against the thresholds used in the proof
l4 = POP4[E4] & 1                                      # ell = a1 + b1 + a2 + b2, of type I
assert any((l4 == t).all() for t in typeI)
thresholds = {1: 0, 2: 4 * 48 * m_low[2], 3: 4 * 48 * m_low[3], 4: 8 * 48 * mD}
say("   canonical pencils D_1 = Gamma_2 + a1 b1 + ell beta_h and 100 random type I pencils per h:")
for h in range(1, 5):
    beta = np.zeros(N, dtype=np.int64)
    for j in range(h):
        beta ^= BIT[4 + 2 * j] * BIT[5 + 2 * j]
    D1 = G2 ^ A1B1 ^ (ell & beta)
    t0 = int(((1 - Q) * D1).sum())
    assert t0 == 4 * wmin[h]
    s_can = slack(D1)
    worst = s_can
    for trial in range(100):
        lI = typeI[int(rng.integers(15))]
        vals = [0] * 10
        for i, e in enumerate(EV):
            if lI[e]:
                vals[i] = int(rng.integers(0, 256)) if trial % 2 else int(rng.integers(0, 1 << (2 * h)))
            elif trial % 5 == 4:
                vals[i] = int(rng.integers(0, 256))
        slopes = random_slopes(vals, int(rng.integers(0, 256)))
        const = random_cubic4() if trial % 3 == 0 else mono4(3)
        D1r = build(lI, beta, slopes, const)
        assert degree(D1r ^ G2) <= 3
        worst = max(worst, slack(D1r))
    say("     h=%d: canonical t0 = %d, level-one slack %d, largest slack over the samples %d, level-two cost at least %d"
        % (h, t0, s_can, worst, thresholds[h]))
    assert worst < max(thresholds[h], 1)
assert slack(G2 ^ A1B1 ^ (ell & beta4)) == 4416
say("   the pencil with h = 4 passes level one with slack 4416 and fails level two: 4 * 48 * 46 = 8832 or 8 * 48 * 16 = 6144")
# ------------------------------------------------------------ 8. the next layer (exploration)
say("8. exploration: polar forms with four values, fibers of an affine map onto F_2^2")


def cost_h(h):
    return 0 if h == 0 else 28 * wmin[h]


def gain_h(h):
    return 512 if h == 0 else sl[h]


comps = set()
for l1 in range(1, 16):
    for l2 in range(1, 16):
        if l1 == l2:
            continue
        for c1 in (0, 1):
            for c2 in (0, 1):
                fib = {}
                for e in range(16):
                    key = ((int(POP4[e & l1]) & 1) ^ c1, (int(POP4[e & l2]) & 1) ^ c2)
                    fib.setdefault(key, []).append(e)
                comps.add(tuple(sorted((sum(1 for e in f if Q4[e] == 0), sum(1 for e in f if Q4[e] == 1))
                                       for f in fib.values())))
assert comps == {((1, 3), (3, 1), (3, 1), (3, 1)), ((2, 2), (2, 2), (2, 2), (4, 0))}
for comp in sorted(comps):
    surv = 0
    for hs in itertools.product(range(5), repeat=4):
        if any(hs[i] > sum(hs) - hs[i] for i in range(4)):
            continue                                   # each form is the sum of the other three
        cost = 64 + sum(ev * cost_h(h) for (ev, od), h in zip(comp, hs))
        budget = 2 * sum(od * gain_h(h) for (ev, od), h in zip(comp, hs)) - 1536
        surv += cost <= budget
    say("   fibers with (even, odd) slices %s: %d of 625 assignments of half ranks pass the crude count" % (comp, surv))
say("all checks passed")
