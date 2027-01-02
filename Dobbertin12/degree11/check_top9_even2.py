"""Exact checks for top9_even2.md: the rank-four type k=2, p=768, D=408 at w=912.

Run with assertions enabled:  python3 -B check_top9_even2.py
Self-contained (numpy only); imports nothing from the repository.
"""
import random
from fractions import Fraction as Fr
from itertools import combinations, product, permutations

import numpy as np

if not __debug__:
    raise RuntimeError("Assertions required")

# ---------------------------------------------------------------------------
# Part A. The squarefree algebra over F2 on eleven bits and the rank-four lemma:
# if rank Xi = 4 then A vanishes on V = im Xi.
# ---------------------------------------------------------------------------
N = 11
FULL = (1 << N) - 1
TRIPLES = [sum(1 << i for i in t) for t in combinations(range(N), 3)]

def mul(f, g):
    out = set()
    for a in f:
        for b in g:
            if a & b == 0:
                out ^= {a | b}
    return frozenset(out)

def contract(w, f):
    out = set()
    for m in f:
        s = m & w
        while s:
            low = s & -s
            out ^= {m ^ low}
            s ^= low
    return frozenset(out)

def divpow(A, k):
    """Parity of the partitions of each 3k-set into k triples of A."""
    out = set()
    for p in combinations(sorted(A), k):
        u = 0
        ok = True
        for t in p:
            if u & t:
                ok = False
                break
            u |= t
        if ok:
            out ^= {u}
    return frozenset(out)

def rank_f2(rows):
    piv = {}
    for v in rows:
        while v:
            hb = v.bit_length() - 1
            if hb in piv:
                v ^= piv[hb]
            else:
                piv[hb] = v
                break
    return list(piv.values())

def evaluate(f, vecs):
    """Value of the alternating form f on the vectors (bitmasks)."""
    tot = 0
    for m in f:
        idx = [i for i in range(N) if m >> i & 1]
        for perm in permutations(idx):
            p = 1
            for v, i in zip(vecs, perm):
                p &= v >> i & 1
            tot ^= p
    return tot

def xi_image(A3):
    """Basis of im Xi, where Xi_ij is the coefficient of A3 at the complement of {i,j}."""
    cols = []
    for j in range(N):
        col = 0
        for i in range(N):
            if i != j and (FULL ^ (1 << i) ^ (1 << j)) in A3:
                col |= 1 << i
        cols.append(col)
    return rank_f2(cols)

def random_vec():
    return random.randrange(1, 1 << N)

random.seed(2027)
# The identities used in the proof, on random dense forms (sanity of the algebra).
for trial in range(40):
    A = frozenset(t for t in TRIPLES if random.random() < 0.5)
    A2, A3 = divpow(A, 2), divpow(A, 3)
    assert mul(A, A) == frozenset() and mul(A2, A) == A3
    a, b, c = random_vec(), random_vec(), random_vec()
    Pa, Pb, Pc = contract(a, A), contract(b, A), contract(c, A)
    assert mul(Pa, Pa) == frozenset()
    lab, lac, lbc = contract(a, Pb), contract(a, Pc), contract(b, Pc)
    alpha = evaluate(A, [a, b, c])
    lhs = contract(a, contract(b, contract(c, A3)))
    rhs = set(A2) if alpha else set()
    for t in (mul(mul(lbc, Pa), A), mul(mul(lac, Pb), A), mul(mul(lab, Pc), A),
              mul(mul(Pa, Pb), Pc)):
        rhs ^= set(t)
    assert lhs == frozenset(rhs)
    assert contract(a, contract(b, A3)) == frozenset(set(mul(lab, A2)) ^ set(mul(mul(Pa, Pb), A)))
print('Part A: triple-contraction identity checked on 40 random dense forms')

found = 0
control = 0
for trial in range(12000):
    A = frozenset(random.sample(TRIPLES, random.randint(8, 40)))
    A3 = divpow(A, 3)
    if not A3:
        continue
    V = xi_image(A3)
    if len(V) != 4:
        continue
    found += 1
    for a, b, c in combinations(V, 3):
        assert evaluate(A, [a, b, c]) == 0
    # control: a random four-space usually carries a nonzero restriction
    W = rank_f2([random_vec() for _ in range(4)])
    if len(W) == 4 and any(evaluate(A, list(t)) for t in combinations(W, 3)):
        control += 1
assert found >= 500 and control >= found // 2
print('Part A: rank Xi = 4 in', found, 'random cubics, A vanishes on V in all;',
      'control: a random four-space does not in', control)

# ---------------------------------------------------------------------------
# Part B. Six-point supports of quadratic functions of rank four on F_2^4.
# ---------------------------------------------------------------------------
def dot(a, b):
    return bin(a & b).count('1') & 1

PAIRS4 = [(i, j) for i in range(4) for j in range(i + 1, 4)]

def alt_rank4(form):           # form: dict pair->bit
    rows = [0] * 4
    for (i, j), q in form.items():
        if q:
            rows[i] |= 1 << j
            rows[j] |= 1 << i
    return len(rank_f2(rows))

SIX = set()
for qs in product((0, 1), repeat=6):
    form = dict(zip(PAIRS4, qs))
    if alt_rank4(form) != 4:
        continue
    for ls in product((0, 1), repeat=4):
        for c0 in (0, 1):
            supp = []
            for b in range(16):
                val = c0
                for (i, j), q in form.items():
                    val ^= q & (b >> i) & (b >> j) & 1
                for i, l in enumerate(ls):
                    val ^= l & (b >> i) & 1
                if val:
                    supp.append(b)
            if len(supp) == 6:
                SIX.add(tuple(supp))
assert len(SIX) == 448

GL4 = []
for cols in product(range(1, 16), repeat=4):
    if len(rank_f2(list(cols))) == 4:
        GL4.append(cols)
assert len(GL4) == 20160

def apply(M, b):
    out = 0
    for i in range(4):
        if b >> i & 1:
            out ^= M[i]
    return out

TYPE_I = (0, 1, 2, 4, 8, 15)
TYPE_II = (1, 2, 3, 4, 8, 12)
orbI = {tuple(sorted(apply(M, b) for b in TYPE_I)) for M in GL4}
orbII = {tuple(sorted(apply(M, b) for b in TYPE_II)) for M in GL4}
assert len(orbI) == 168 and len(orbII) == 280 and orbI | orbII == SIX
assert tuple(sorted(b ^ 3 for b in TYPE_I)) in orbII      # a translate of type I
print('Part B: 448 six-point quadric supports, GL(4,2)-orbits of sizes 168 and 280,',
      'exchanged by translation')

# ---------------------------------------------------------------------------
# Part C. Fibre patterns: y on V=F_2^4 with values r(4G-1), in the span of the
# six characters of Omega-bar. Information-set enumeration, then direct checks.
# ---------------------------------------------------------------------------
CHI = np.array([[1 - 2 * dot(b, h) for h in range(16)] for b in range(16)], dtype=np.int64)

def exact_inverse(M):
    n = len(M)
    A = [[Fr(int(x)) for x in row] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for col in range(n):
        piv = next(i for i in range(col, n) if A[i][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for i in range(n):
            if i != col and A[i][col] != 0:
                f = A[i][col]
                A[i] = [x - f * y for x, y in zip(A[i], A[col])]
    return [row[n:] for row in A]

def patterns(chars, allowed):
    chars = list(chars)
    m = len(chars)
    sub = CHI[chars].T                           # 16 x m: chi_beta(h)
    for rows in combinations(range(16), m):
        M = sub[list(rows)]
        inv = exact_inverse(M.tolist()) if round(abs(np.linalg.det(M))) else None
        if inv is not None:
            break
    den = 1
    for row in inv:
        for x in row:
            den = den * x.denominator // np.gcd(den, x.denominator)
    Minv = np.array([[int(x * den) for x in row] for row in inv], dtype=np.int64)
    P = sub @ Minv                               # y_all * den = P @ y_rows
    vals = np.array(sorted(allowed), dtype=np.int64)
    idx = np.array(list(product(range(len(vals)), repeat=m)), dtype=np.int64)
    Yall = vals[idx] @ P.T
    Yall = Yall[np.all(Yall % den == 0, axis=1)] // den
    lut = np.zeros(65, dtype=bool)
    lut[vals + 32] = True
    Yall = Yall[np.all((np.abs(Yall) <= 32) & lut[np.clip(Yall + 32, 0, 64)], axis=1)]
    # direct verification of every pattern
    F = Yall @ CHI.T
    others = [b for b in range(16) if b not in chars]
    assert np.all(F[:, others] == 0)
    assert np.all(np.isin(Yall, vals))
    return Yall

A0 = [s * v for s in (1, -1) for v in (1, 3, 11, 15)]          # z1'=0: G in {0,1,3,4}
A1 = A0 + [7, -7]                                              # G=2 allowed

def invariants(Y):
    r = np.where((-Y) % 4 == 1, 1, -1)
    assert np.all((Y + r) % 4 == 0)
    G = (Y * r + 1) // 4
    assert np.all(Y == r * (4 * G - 1)) and G.min() >= 0 and G.max() <= 4
    R = r @ CHI.T
    YF = Y @ CHI.T
    return r, G, R, YF

STATS = {}
for name, Om in (('I', TYPE_I), ('II', TYPE_II)):
    notOm = [b for b in range(16) if b not in Om]
    for lab, allowed in (('A0', A0), ('A1', A1)):
        Y = patterns(Om, allowed)
        r, G, R, YF = invariants(Y)
        cpr = (G % 2).sum(1)
        z1 = (G == 2).sum(1)
        res = (G.sum(1) - cpr) % 8
        # r is quadratic on V in every pattern (consistent with Part A)
        f = (1 - r) // 2
        anf = f.copy()
        for i in range(4):
            for h in range(16):
                if h >> i & 1:
                    anf[:, h] ^= anf[:, h ^ (1 << i)]
        assert all(anf[:, h].max() == 0 for h in range(16) if bin(h).count('1') >= 3)
        # the common residue of Y mod 8 is zero for in-span fibres
        assert np.all(YF % 8 == 0)
        if lab == 'A0':
            assert np.all(res == 0)
            bent = np.all(R * R == 16, axis=1)
            affine = (np.sum(R * R == 256, axis=1) == 1) & (np.sum(R != 0, axis=1) == 1)
            assert np.all(bent | affine)
            beta0 = np.argmax(np.abs(R), axis=1)
            # affine fibres concentrated off Omega-bar all have c'=4
            assert set(cpr[affine & ~np.isin(beta0, Om)].tolist()) == {4}
            # r-energy off Omega-bar: at most 64c' + 96[bent] on every pattern
            Eoff = (R[:, notOm] ** 2).sum(1)
            assert np.all(Eoff <= 64 * cpr + 96 * bent)
            assert np.all(Eoff[bent] == 160)
            assert set(cpr[bent].tolist()) == {1, 5} and set(cpr[affine].tolist()) <= {0, 4, 8, 16}
            # bent, c'=1: per character of Omega-bar R^2=16, Y^2=64, RY=-32
            b1 = bent & (cpr == 1)
            for b in Om:
                assert np.all(R[b1, b] ** 2 == 16) and np.all(YF[b1, b] ** 2 == 64)
                assert np.all(R[b1, b] * YF[b1, b] == -32)
            assert np.all(R[bent][:, notOm] ** 2 == 16)
            # affine, c'=0: three kinds, described at the concentration character beta0
            kinds = {}
            for i in np.nonzero(affine & (cpr == 0))[0]:
                b0 = beta0[i]
                other = sorted(int(abs(YF[i, b])) for b in Om if b != b0 and YF[i, b] != 0)
                key = (int(abs(YF[i, b0])), int(R[i, b0] * YF[i, b0]), tuple(other))
                kinds[key] = kinds.get(key, 0) + 1
            assert set(kinds) == {(16, -256, ()), (240, 3840, ()), (112, 1792, (128,))}, kinds
            STATS[(name, lab)] = (len(Y), int(bent.sum()), int(affine.sum()), sorted(kinds.items()))
        else:
            assert not np.any(np.isin(z1, (2, 3)))
            assert np.all(res[z1 == 1] == 2)
            STATS[(name, lab)] = (len(Y), sorted(set(z1.tolist())))
    print('Part C: type', name, Om, 'A0:', STATS[(name, 'A0')][:3],
          'A1:', STATS[(name, 'A1')])
assert STATS[('I', 'A0')] == STATS[('II', 'A0')] and STATS[('I', 'A1')] == STATS[('II', 'A1')]
print('Part C: c=0 kinds', STATS[('I', 'A0')][3])

# Negative control: the congruence is special to quadric supports.
bad = (0, 1, 2, 3, 4, 8)          # not a quadric support
assert bad not in SIX
Yb = patterns(bad, A0)
rb, Gb, Rb, Yfb = invariants(Yb)
assert np.any((Gb.sum(1) - (Gb % 2).sum(1)) % 8 != 0)
print('Part C control: for the non-quadric six-set', bad, 'the congruence fails on',
      int(np.sum((Gb.sum(1) - (Gb % 2).sum(1)) % 8 != 0)), 'of', len(Yb), 'patterns')

# ---------------------------------------------------------------------------
# Part D. Global congruence: sum G = 4352 - 8D - 2e, so sum G - c = c (mod 8).
# ---------------------------------------------------------------------------
D, w = 408, 912
for c, z1 in [(100, 0)] + [(96, z) for z in range(4)]:
    e = 3 * c + 4 * z1
    slack = 7680 - 14 * D - 768 - 4 * e
    sumG = 4352 - 8 * D - 2 * e
    assert (sumG - c) % 8 == c % 8
    if slack == 0:
        # every fibre is in the span. c=100: z1=0, fibre residues 0. c=96, z1=3:
        # three fibres with z1'=1 (no fibre has z1' in {2,3}), residues 2 each.
        local = 0 if z1 == 0 else 2 * z1
        assert local % 8 != (sumG - c) % 8
        print('Part D: c', c, 'z1', z1, 'zero slack, local residue', local % 8,
              'global', (sumG - c) % 8, '-> excluded')
    elif z1 in (1, 2):
        assert (2 * z1) % 8 != (sumG - c) % 8
        print('Part D: c', c, 'z1', z1, 'slack', slack, ': excluded when every fibre is in the span')
    else:
        print('Part D: c', c, 'z1', z1, 'slack', slack, ': congruence passes, see Part E')
# control: the congruence alone does not exclude c=104 with zero local residue
assert (4352 - 8 * D - 2 * 3 * 104 - 104) % 8 == 0

# ---------------------------------------------------------------------------
# Part E. c=96, z1=0, every fibre in the span.
# ---------------------------------------------------------------------------
# (i) Subspaces of alternating forms on F_2^4 whose nonzero members are all
# nondegenerate have dimension at most two.
forms = list(range(64))
def nondeg(x):
    return alt_rank4(dict(zip(PAIRS4, [(x >> k) & 1 for k in range(6)]))) == 4
ND = [x for x in forms if nondeg(x)]
assert len(ND) == 28
aniso2 = 0
for a, b in combinations(ND, 2):
    if nondeg(a ^ b):
        aniso2 += 1
        for c in ND:
            if c in (a, b, a ^ b):
                continue
            assert not all(nondeg(s) for s in (c, a ^ c, b ^ c, a ^ b ^ c))
assert aniso2 > 0
# hence N4 = #{tau: B(tau) nondegenerate} lies in {0, 64, 96, 128}
# (ii) N4 >= 90: 8 sum_{off Omega} x^2 = 32 sum_{off Omega} |v| >= 32(1228-768) = 14720,
# while the left side is the r-energy off Omega-bar, at most 64c + 96 N4 = 6144 + 96 N4.
assert 8 * 4 * (1024 + D // 2 - 768) == 14720
assert 64 * 96 + 96 * 89 < 14720 <= 64 * 96 + 96 * 96
# (iii) N4 = 96: then every bent fibre has c'=1 and the 32 affine fibres have c'=0
# (Part C: three kinds). For a character beta of Omega-bar let al1, al2, al3p be the
# numbers of affine fibres of the three kinds concentrated at beta, and al3pp the
# number of third-kind fibres with |Y|=128 at beta. The identity for Y^2 reads
#   96*64 + 256 al1 + 57600 al2 + 12544 al3p + 16384 al3pp = 512(128 + s),
# with s the slack on the coset, a multiple of 8. Totals: sum s = 48, the al3p and
# al3pp add to the same a3, and al1+al2+al3p add to 32.
def per_character(smax, step=8):
    out = []
    for al2 in range(0, 7):
        for al3p in range(0, 33):
            for al3pp in range(0, 33):
                for s in range(0, smax + 1, step):
                    rest = 512 * (128 + s) - (96 * 64 + 57600 * al2 + 12544 * al3p + 16384 * al3pp)
                    if rest < 0 or rest % 256 or rest // 256 > 32:
                        continue
                    out.append((rest // 256, al2, al3p, al3pp, s))
    return out

pool = per_character(48)
assert pool and all((a1 + a2 + a3p) % 16 == 8 for a1, a2, a3p, a3pp, s in pool)
assert 6 * 8 > 32          # six characters, each with at least 8 of the 32 affine fibres
# control: if the coset slack could be 4 mod 8, fewer than 8 fibres would be possible
assert any(a1 + a2 + a3p < 8 for a1, a2, a3p, a3pp, s in per_character(48, step=4))
print('Part E: anisotropic subspaces have dimension <= 2; N4 >= 90; at N4=96 each of the',
      'six characters carries 8 mod 16 affine fibres (', len(pool), 'states), 48 > 32')

# ---------------------------------------------------------------------------
# Part F. k=0, p=0 at 912 with c=80. The slack for p=0 is 960-2D-e/2 with
# e=3c+4z1. An empty nine-flat with fewer than eight occurrences of Y1=r costs
# at least 128 (upper712, cost of an empty nine-flat). If every hyperplane side
# with at most seven occurrences carries at least 40 points of C, then for
# z1<=15 one has F(a)Zhat(a)<=0 for a!=0, with F(a)!=0 only where Zhat(a)!=0,
# and sum_{a!=0} F(a)Zhat(a) = -80 z1. Hence sum_{a!=0}|F(a)| <= 80 z1 and
# sum_{a!=0} F(a)^2 <= 80*80*z1, against Parseval 2048*80-80^2.
# ---------------------------------------------------------------------------
c80_left = []
for D in range(400, 424, 4):
    for z1 in range(0, 60):
        e = 3 * 80 + 4 * z1
        if 960 - 2 * D - Fr(e, 2) < 0:
            continue                       # negative slack: impossible anyway
        if e > 1920 - 4 * D:
            continue
        assert 960 - 2 * D - Fr(e, 2) < 128   # every empty nine-flat has >= 8 occurrences
        if z1 < 8:
            continue                           # excluded in top9_even912 already
        if z1 <= 15:
            assert 80 * 80 * z1 < 2048 * 80 - 80 ** 2
            continue
        c80_left.append((D, z1))
assert c80_left == [(400, z) for z in range(16, 21)] + [(404, 16)], c80_left
# control: the Parseval comparison alone would not exclude z1=25
assert not 80 * 80 * 25 < 2048 * 80 - 80 ** 2
print('Part F: k=0, p=0, c=80 excluded for z1<=15; left (D,z1):', c80_left)

# ---------------------------------------------------------------------------
# Part G. The case epsilon=4 of the rank-four type at c=96. Then z1=0, g lies in
# {0,+-2} off Omega, and every fibre has Y=+-4 at the ten characters off Omega-bar,
# except that one character may carry +-12 (three points in one coset). We list
# all fibre patterns with values in A0, such spectra off Omega-bar, and Y=4 mod 8
# on Omega-bar, up to the symmetries of Omega-bar, and check an exact certificate.
# ---------------------------------------------------------------------------
OMB = TYPE_I
OFF = [b for b in range(16) if b not in OMB]
POSI = {b: i for i, b in enumerate(OFF)}
STAB = [M for M in GL4 if {apply(M, b) for b in OMB} == set(OMB)]
assert len(STAB) == 120
SPERM = [[POSI[apply(M, b)] for b in OFF] for M in STAB]
TWIST = [[int(CHI[b, h]) for b in OFF] for h in range(16)]

def orbit_reps(vectors):
    index = {v: i for i, v in enumerate(vectors)}
    parent = list(range(len(vectors)))
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for i, v in enumerate(vectors):
        images = []
        for p in SPERM:
            w = [0] * 10
            for k in range(10):
                w[p[k]] = v[k]
            images.append(tuple(w))
        for h in (1, 2, 4, 8):
            images.append(tuple(TWIST[h][k] * v[k] for k in range(10)))
        images.append(tuple(-x for x in v))
        for w in images:
            a, b = find(i), find(index[w])     # KeyError would mean the set is not closed
            if a != b:
                parent[a] = b
    orbits = {}
    for i in range(len(vectors)):
        orbits.setdefault(find(i), []).append(vectors[i])
    rep = {v: o[0] for o in orbits.values() for v in o}
    return [(o[0], len(o)) for o in orbits.values()], rep

# information set for the span of the six characters of Omega-bar
SUBO = CHI[list(OMB)].T
for INFO in combinations(range(16), 6):
    if round(abs(np.linalg.det(SUBO[list(INFO)]))):
        break
INFO = list(INFO)
INV = exact_inverse(SUBO[INFO].tolist())
DENO = 1
for row in INV:
    for x in row:
        DENO = DENO * x.denominator // np.gcd(DENO, x.denominator)
PO = SUBO @ np.array([[int(x * DENO) for x in row] for row in INV], dtype=np.int64)
A0ARR = np.array(A0, dtype=np.int64)
YINFO = A0ARR[np.array(list(product(range(8), repeat=6)), dtype=np.int64)]

def patterns_off(offvec):
    """All y with values in A0 whose transform equals offvec off Omega-bar."""
    off = np.array(offvec, dtype=np.int64)
    yoff16 = CHI[OFF].T @ off                     # 16 * (part of y spanned off Omega-bar)
    yon = (16 * YINFO - yoff16[INFO][None, :]) @ PO.T
    yon = yon[np.all(yon % DENO == 0, axis=1)] // DENO
    y16 = yon + yoff16[None, :]
    y = y16[np.all(y16 % 16 == 0, axis=1)] // 16
    y = y[np.all(np.isin(y, A0ARR), axis=1)]
    F = y @ CHI.T
    assert np.all(F[:, OFF] == off[None, :])
    return y

def aggregate(y):
    r, G, R, YF = invariants(y)
    O, E = list(OMB), OFF
    return np.stack([(R[:, O] ** 2).sum(1), (YF[:, O] ** 2).sum(1), (R[:, O] * YF[:, O]).sum(1),
                     (R[:, E] ** 2).sum(1), (YF[:, E] ** 2).sum(1), (R[:, E] * YF[:, E]).sum(1),
                     (G % 2).sum(1), (G * (4 - G)).sum(1)], axis=1)

# certificate: multipliers of the identities
#   sum_F R2_O = 8 sum_Omega x^2,  sum_F Y2_O = 512 sum_Omega g^2,  sum_F RY_O = 64 sum_Omega xg,
#   the same off Omega, #Omega = 768, sum |v| = 1024+D/2, sum xv - e = 128+4D.
CERT = dict(cntO=774144, R2O=-85200, Y2O=1585, RYO=-22190, R2E=-149712, Y2E=3097,
            RYE=-183470, m=6342656, xv=-5566720)

def fibre_value(agg, C):
    return (C['R2O'] * agg[:, 0] + C['Y2O'] * agg[:, 1] + C['RYO'] * agg[:, 2]
            + C['R2E'] * agg[:, 3] + C['Y2E'] * agg[:, 4] + C['RYE'] * agg[:, 5] - C['xv'] * agg[:, 7])

def point_value(x, v, onomega, C):
    g = x - 2 * v
    if onomega:
        base = C['cntO'] - 8 * C['R2O'] * x * x - 512 * C['Y2O'] * g * g - 64 * C['RYO'] * x * g
    else:
        base = -8 * C['R2E'] * x * x - 512 * C['Y2E'] * g * g - 64 * C['RYE'] * x * g
    return base + C['m'] * abs(v) + C['xv'] * x * v

eps4_vectors = []
for signs in product((4, -4), repeat=10):
    eps4_vectors.append(tuple(signs))
    for j in range(10):
        eps4_vectors.append(tuple(3 * s if k == j else s for k, s in enumerate(signs)))
assert len(eps4_vectors) == 1024 * 11
reps, rep_map = orbit_reps(eps4_vectors)
total = 0
agg_all = []
agg_of = {}
for rep, size in reps:
    y = patterns_off(rep)
    assert len(y) > 0
    F = y @ CHI.T
    assert np.all(F % 8 == 4)                   # epsilon=4 holds automatically
    total += size * len(y)
    agg = aggregate(y)
    assert np.all(fibre_value(agg, CERT) >= 0)
    agg_all.append(agg)
    agg_of[rep] = {tuple(a) for a in agg}
# the unreduced enumeration in scratch found 723712 + 4755840 patterns
assert total == 723712 + 4755840, total
# cross-check the reduction: direct enumeration for random spectra gives the
# aggregates of their orbit representatives
rng = random.Random(912)
for _ in range(6):
    v = rng.choice(eps4_vectors)
    assert {tuple(a) for a in aggregate(patterns_off(v))} == agg_of[rep_map[v]]
# points: every state with slack (x-2v)^2-[x odd] <= 48, i.e. |g| <= 7
npts = 0
for x in range(-15, 16):
    for v in (-1, 0, 1):
        if (x - 2 * v) ** 2 - (x % 2) > 48:
            continue
        npts += 1
        assert point_value(x, v, x % 2 == 1, CERT) >= 0
assert npts > 0
D = 408
rhs = 768 * CERT['cntO'] + (1024 + D // 2) * CERT['m'] + (128 + 4 * D) * CERT['xv']
assert rhs < 0
# controls: the fibre inequality fails on patterns with epsilon=0, and a weaker
# multiplier for Y2 off Omega-bar breaks it on some epsilon=4 pattern
inspan = aggregate(patterns(OMB, A0))
assert np.any(fibre_value(inspan, CERT) < 0)
weak = dict(CERT, Y2E=CERT['Y2E'] - 1)
assert any(np.any(fibre_value(a, weak) < 0) for a in agg_all)
print('Part G: epsilon=4 has', total, 'fibre patterns in', len(reps), 'orbits of spectra;',
      'certificate holds on all of them and on', npts, 'point states, sum', rhs)
print('All checks passed')
