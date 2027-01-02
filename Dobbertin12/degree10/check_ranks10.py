#!/usr/bin/env python3
"""Checks for allranks10.md (degree ten, every parity rank and type).

Sections A to F follow the verification section of the note.  Every array is
int64.  Run:  python3 check_ranks10.py      (about one minute)
"""
import itertools
import sys
import numpy as np
from ranks10_lib import *

rng = np.random.default_rng(20270101)


def say(*a):
    print(*a)
    sys.stdout.flush()


# ---------------------------------------------------------------- section A
say("A. normal forms: weights and the Gamma identities (17 cases)")
for k, typ in cases():
    u, q = normal_form(k, typ)
    Q = q & 1
    assert int(Q.sum()) == weight_of_type(k, typ)
    assert degree(Q) == 2
    # e_2 and e_4 of the monomials of q are digits one and two of q
    assert (monomial_count(Q) == q).all()
    d1, d2 = (q >> 1) & 1, (q >> 2) & 1
    G2, G3, G4, G5 = (gamma(k, m) for m in (2, 3, 4, 5))
    u2 = u & 1
    assert degree(d1 ^ G2) <= 3
    assert degree(d2 ^ G4) <= 7
    assert ((u2 & G2) == G3).all() and ((u2 & G4) == G5).all()
    for m, G in ((2, G2), (3, G3), (4, G4), (5, G5)):
        assert degree(G) == (2 * m if k >= m else -1)
    # (1+Q) d1 has sixth part Gamma_3, and Q (d1 + d2) has tenth part Gamma_5
    assert (top_part((1 - Q) * d1, 6) == mobius_xor(G3)).all() and degree((1 - Q) * d1) <= 6
    assert (top_part(Q * (d1 ^ d2), 10) == mobius_xor(G5)).all()
say("   weights, digits of q, u Gamma_2 = Gamma_3, u Gamma_4 = Gamma_5: ok")


# ---------------------------------------------------------------- section B
def carry_residues(Y):
    """B_0..B_3 of the normal form Y = sum 2^j B_j mod 16, recovered digit by
    digit with the carry formula of Lemma 2."""
    D = [(Y >> j) & 1 for j in range(4)]
    B0 = D[0]
    c0 = monomial_count(B0)
    B1 = D[1] ^ e_sym(c0, 2)
    c1 = monomial_count(B1)
    B2 = D[2] ^ e_sym(c0, 4) ^ e_sym(c1, 2) ^ (e_sym(c0, 2) & B1)
    c2 = monomial_count(B2)
    B3 = (D[3] ^ e_sym(c0, 8) ^ (e_sym(c0, 6) & B1) ^ (e_sym(c0, 4) & e_sym(c1, 2))
          ^ (e_sym(c0, 4) & B2) ^ (e_sym(c0, 2) & e_sym(c1, 3)) ^ (e_sym(c0, 2) & B1 & B2)
          ^ e_sym(c1, 4) ^ (e_sym(c1, 2) & B2) ^ e_sym(c2, 2))
    return [B0, B1, B2, B3]


def check_free(f, A, k):
    """Coordinate-free statements of Theorem 1 for one sample."""
    Y = walsh_Y(f)
    assert int((Y * Y).sum()) == 1 << 18
    coef = mobius_int(Y)
    for s in range(2, 12):
        assert (coef[POP == s] % (1 << (s - 2)) == 0).all()
    assert abs(int(coef[N - 1])) == 512
    Q = Y & 1
    anfQ = mobius_xor(Q)
    assert degree(Q) == 2
    for i in range(n):
        for j in range(i + 1, n):
            assert anfQ[(1 << i) | (1 << j)] == A[i, j]
            assert anfQ[(1 << i) | (1 << j)] == mobius_xor(f)[(N - 1) ^ (1 << i) ^ (1 << j)]
    B = carry_residues(Y)
    for j in range(4):
        assert degree(B[j]) <= j + 2, (j, degree(B[j]))
    D1, D2 = (Y >> 1) & 1, (Y >> 2) & 1
    assert degree(D1) <= 4 and degree(D2) <= 8
    T0 = (1 - Q) * D1
    assert degree(T0) <= (6 if k >= 3 else 5)
    assert degree(Q * (D1 ^ D2)) <= 10
    return Y


def check_adapted(Y, k, typ):
    """Statements of Theorem 1 in adapted coordinates."""
    u, q = normal_form(k, typ)
    Q = q & 1
    assert ((Y & 1) == Q).all()
    D1, D2 = (Y >> 1) & 1, (Y >> 2) & 1
    c = D1 ^ gamma(k, 2)
    assert degree(c) <= 3
    T0 = (1 - Q) * D1
    assert (top_part(T0, 6) == mobius_xor(gamma(k, 3))).all()
    assert (top_part(D2, 8) == mobius_xor(gamma(k, 4))).all()
    Hodd = Q * (D1 ^ D2)
    assert (top_part(Hodd, 10) == mobius_xor(gamma(k, 5))).all()
    r = 1 - 2 * D1
    rY = r * Y
    odd = Q == 1
    assert (rY[odd] % 4 == 1).all()
    assert (((rY[odd] % 8) == 5) == (Hodd[odd] == 1)).all()
    ev = Q == 0
    assert (((Y[ev] % 4) == 2) == (T0[ev] == 1)).all()
    assert (((Y[ev] % 8) == 4) == (((1 - D1) * D2)[ev] == 1)).all()
    # Lemma 9: on each slice, D_2 = e_2(slice of D_1) + D + cubic, D a common quartic form
    ni = 2 * k + (1 if typ == "B" else 0)
    nz = n - ni
    if nz >= 4:
        D1s, D2s = D1.reshape(1 << nz, 1 << ni), D2.reshape(1 << nz, 1 << ni)
        common, raw = None, set()
        for e in range(1 << ni):
            cnt = zeta_int(mobius_xor(D1s[:, e]))
            X = D2s[:, e] ^ e_sym(cnt, 2)
            assert degree(X) <= 4
            tp = top_part(X, 4)
            if common is None:
                common = tp
            assert (tp == common).all()
            raw.add((degree(D2s[:, e]), tuple(top_part(D2s[:, e], 4).tolist())))
        LEMMA9["slices"] += 1 << ni
        LEMMA9["uncorrected_varies"] += len(raw) > 1
    return c


def check_identities(f, Y):
    """Parseval defects, the L1 principle, and the gauge for one sample."""
    F = 1 - 2 * f
    Q, D1 = Y & 1, (Y >> 1) & 1
    wq = int(Q.sum())
    r = 1 - 2 * D1
    g = Q * r
    S = int((g * Y).sum())
    lev0 = int(((1 - Q) * (64 - Y * Y) + Q * (81 - Y * Y)).sum())
    lev1 = int(((1 - Q) * (64 - Y * Y) + Q * (64 - (Y - r) ** 2)).sum())
    assert lev0 == 17 * wq and lev1 == 2 * S - wq
    gh = fwht(g)
    assert 8 * S == int((gh * F).sum())
    L1 = int(np.abs(gh).sum())
    assert 8 * S <= L1
    Fstar = np.where(gh >= 0, 1, -1).astype(np.int64)
    assert int((g * fwht(Fstar)).sum()) == L1          # the bound is attained by sign(g^)
    # gauge: translation of f multiplies W by a character, and f+1 negates W
    t = int(rng.integers(1, N))
    Yt = walsh_Y(f[IDX ^ t])
    chi = POP[IDX & t] & 1
    assert (Yt == (1 - 2 * chi) * Y).all()
    assert (((Yt >> 1) & 1) == (D1 ^ (Q & chi))).all()
    assert ((((-Y) >> 1) & 1) == (D1 ^ Q)).all()
    assert level1(Q, D1 ^ (Q & chi))[2] == L1 and level1(Q, D1 ^ Q)[2] == L1
    assert level1(Q, D1 ^ (Q & chi))[1] == level1(Q, D1)[1]
    return L1, S, wq


def fwht_rows(M):
    return np.array([fwht(row) for row in M], dtype=np.int64)


def check_slices(f, Y):
    """Slice lemma and type lemma for coordinate slices."""
    F = 1 - 2 * f
    for m in (2, 4, 6):
        Ys = Y.reshape(1 << (n - m), 1 << m)          # [z, e]
        Fs = F.reshape(1 << (n - m), 1 << m)          # [x_z, x_e]
        Yt = fwht_rows(Ys.T).T                        # [zeta, e]
        WF = fwht_rows(Fs)                            # [zeta, e]
        assert (Yt == (1 << (9 - m)) * WF).all()
    for d in (4, 6, 8):
        e0 = int(rng.integers(1 << (n - d)))
        for kind in range(3):
            if kind == 0:
                rho = 1 - 2 * (POP[np.arange(1 << d) & int(rng.integers(1 << d))] & 1)
            elif kind == 1:
                rho = 1 - 2 * rng.integers(0, 2, size=1 << d, dtype=np.int64)
            else:
                pairs = sum(((np.arange(1 << d) >> (2 * i)) & 1) * ((np.arange(1 << d) >> (2 * i + 1)) & 1)
                            for i in range(d // 2))
                rho = 1 - 2 * (pairs & 1)
            lam_num = int(np.abs(fwht(rho)).sum())    # = 2^d lambda
            g = np.zeros(N, dtype=np.int64)
            flat = (np.arange(1 << d, dtype=np.int64) << (n - d)) | e0
            g[flat] = rho
            L1 = int(np.abs(fwht(g)).sum())
            assert L1 == (1 << (n - d)) * lam_num
            assert 8 * abs(int((g * Y).sum())) <= L1
            if kind == 0:
                assert L1 == 4096                     # characters: |sum| <= 512
            if kind == 2:
                assert lam_num == (1 << d) * (1 << (d // 2))


LEMMA9 = {"slices": 0, "uncorrected_varies": 0}
say("B/C. random samples: structure theorem, identities, L1 principle, slices")
count = {}
for k in range(1, 7):
    for _ in range(8):                                 # random coordinates
        f, A = random_degree10(rng, k)
        Y = check_free(f, A, k)
        check_identities(f, Y)
    want = ["H", "E"] if k == 6 else ["H", "E", "B"]
    for typ in want:
        done = 0
        while done < 8:
            f, A = random_degree10(rng, k, standard=True)
            Y = walsh_Y(f)
            anf = mobius_xor(Y & 1)
            lam = sum(1 << j for j in range(2 * k, n) if anf[1 << j])
            if typ == "B" and lam == 0:
                continue
            if typ != "B":
                if lam:
                    Y0 = Y
                    f = add_three_flat(f, lam, rng)
                    Y = walsh_Y(f)
                    assert (((Y ^ Y0) & 1) == (1 ^ (POP[IDX & lam] & 1))).all()
                for _try in range(60):
                    if normalize(Y, k)[1] == typ:
                        break
                    w = int(rng.integers(1, 1 << (2 * k)))
                    Y0 = Y
                    f = add_three_flat(f, w, rng)
                    Y = walsh_Y(f)
                    assert (((Y ^ Y0) & 1) == (1 ^ (POP[IDX & w] & 1))).all()
                else:
                    raise RuntimeError("type not reached")
            check_free(f, A, k)
            Yn, t = normalize(Y, k)
            assert t == typ
            assert sorted(Yn.tolist()) == sorted(Y.tolist())
            check_adapted(Yn, k, typ)
            check_identities(f, Y)
            if done == 0:
                check_slices(f, Y)
            done += 1
        count[(k, typ)] = done
say("   samples per case:", min(count.values()), "adapted, all 17 cases, plus 8 per rank in random coordinates: ok")

say("   Lemma 9 (second digit on slices): %d slices ok, and without the divided-square term the fourth parts vary in %d samples" % (LEMMA9["slices"], LEMMA9["uncorrected_varies"]))
assert LEMMA9["uncorrected_varies"] > 0

# negative controls for section B
f, A = random_degree10(rng, 3)
g = f.copy()
g[0] ^= 1                                              # weight becomes odd
try:
    walsh_Y(g)
    raise SystemExit("negative control failed: odd weight accepted")
except AssertionError:
    pass
anf = rng.integers(0, 2, size=N, dtype=np.int64)
anf[POP >= 10] = 0
bad = 0
for _ in range(6):                                     # weight 2 mod 4: W = 4 mod 8 everywhere
    anf = rng.integers(0, 2, size=N, dtype=np.int64)
    anf[POP >= 10] = 0
    h = mobius_xor(anf)
    if int(h.sum()) % 4 == 2:
        assert (fwht(1 - 2 * h) % 8 == 4).all()
        bad += 1
# a degree-eleven function with integral W/8 somewhere does not have quadratic parity structure
f11 = mobius_xor((rng.integers(0, 2, size=N, dtype=np.int64)) * (POP <= 11).astype(np.int64))
W11 = fwht(1 - 2 * f11)
assert not (W11 % 8 == 0).all()
# a wrong carry formula is detected: drop the carry term e_2(B_0) B_1 from digit two
f, A = random_degree10(rng, 6)
Y = walsh_Y(f)
c0 = monomial_count(Y & 1)
B1 = ((Y >> 1) & 1) ^ e_sym(c0, 2)
wrongB2 = ((Y >> 2) & 1) ^ e_sym(c0, 4) ^ e_sym(monomial_count(B1), 2)
assert degree(wrongB2) > 4
say("   negative controls (odd weight, weight 2 mod 4 on %d samples, degree eleven, wrong carry): flagged" % bad)


# ---------------------------------------------------------------- section D
say("D. local states")
even_cost = {abs(y): 64 - y * y for y in range(-8, 9, 2)}
assert even_cost == {0: 64, 2: 60, 4: 48, 6: 28, 8: 0}
odd0, odd1 = {}, {}
for y in range(-9, 10, 2):
    r = 1 if y % 4 == 1 else -1
    assert (r * y) % 4 == 1 and r * y in (-7, -3, 1, 5, 9)
    odd0[abs(y)] = 81 - y * y
    odd1[abs(y)] = 64 - (y - r) ** 2
    assert odd0[abs(y)] - odd1[abs(y)] == 18 - 2 * r * y
    assert ((r * y) % 8 == 5) == (abs(y) in (3, 5))
assert odd0 == {1: 80, 3: 72, 5: 56, 7: 32, 9: 0}
assert odd1 == {1: 64, 3: 48, 5: 48, 7: 0, 9: 0}
for y in range(-8, 9, 2):
    T = 1 if y % 4 == 2 else 0
    assert (64 - y * y >= 28) if T else (64 - y * y in (0, 48, 64))
for y in (-6, -2, 2, 6):                               # even side at level two (remark in section 7)
    rp = 1 - 2 * ((y >> 2) & 1)
    assert rp * y in (2, -6) and (y + 2 * rp) ** 2 == 16
say("   even costs", even_cost)
say("   odd costs, level 0", odd0, " level 1", odd1)


# ---------------------------------------------------------------- section E
def pairing_ranks(top, nv, d):
    """Ranks of the blocks M_{i, nv-d-i} of the pairing defined by a form of
    degree d on nv variables whose monomials are the bit masks in top."""
    full = (1 << nv) - 1
    top = set(top)
    e = nv - d
    by_size = [[] for _ in range(e + 1)]
    for m in range(1 << nv):
        c = bin(m).count("1")
        if c <= e:
            by_size[c].append(m)
    out = []
    for i in range(e + 1):
        cols = {m: j for j, m in enumerate(by_size[e - i])}
        rows = []
        for m in by_size[i]:
            r = 0
            for t in top:
                rest = full ^ t                        # m and m' partition the complement of t
                if m & ~rest & full:
                    continue
                r ^= 1 << cols[rest ^ m]
            rows.append(r)
        out.append(gf2_rank(rows))
    return out


def gamma_masks(k, m):
    pairs = [(1 << (2 * i)) | (1 << (2 * i + 1)) for i in range(k)]
    return [sum(c) for c in itertools.combinations(pairs, m)]


say("E. Gram pairing bounds")
gram_t0, gram_odd = {}, {}
for k in range(3, 7):
    sec = pairing_ranks(gamma_masks(k, 3), 2 * k, 6)
    full = pairing_ranks(gamma_masks(k, 3), 12, 6)
    assert sum(full) == sum(sec) * (1 << (12 - 2 * k))
    gram_t0[k] = sum(full)
    say("   Gamma_3, k=%d: section blocks %s sum %d, twelve variables sum %d" % (k, sec, sum(sec), sum(full)))
assert [gram_t0[k] for k in range(3, 7)] == [64, 160, 264, 364]
assert pairing_ranks(gamma_masks(6, 3), 12, 6) == [1, 12, 65, 208, 65, 12, 1]
for k in (5, 6):
    full = pairing_ranks(gamma_masks(k, 5), 12, 10)
    gram_odd[k] = sum(full)
    say("   Gamma_5, k=%d: blocks %s sum %d" % (k, full, sum(full)))
assert gram_odd == {5: 4, 6: 14}
gram_div = []
for h in range(2, 6):                                  # divided squares Gamma(R), rank 2h, on 2h variables
    blocks = pairing_ranks(gamma_masks(h, 2), 2 * h, 4)
    gram_div.append(sum(blocks))
    say("   Gamma_2 on %d variables: blocks %s sum %d" % (2 * h, blocks, sum(blocks)))
assert gram_div == [1, 8, 46, 232]
assert sum(pairing_ranks(gamma_masks(3, 2), 8, 4)) == 32 and sum(pairing_ranks(gamma_masks(2, 2), 8, 4)) == 16

# cross-check of the lemma on six variables: block sum <= rank of the full Gram matrix <= weight
nv = 6
pop6 = POP[: 1 << nv]
mons = [m for m in range(1 << nv) if pop6[m] <= 3]
evalm = np.array([[1 if (x & m) == m else 0 for x in range(1 << nv)] for m in mons], dtype=np.int64)
tight = 0
for trial in range(300):
    if trial == 0:
        h = np.array([1 if (x & 7) == 7 else 0 for x in range(1 << nv)], dtype=np.int64)   # x1 x2 x3
    else:
        anf = rng.integers(0, 2, size=1 << nv, dtype=np.int64)
        anf[pop6 > 3] = 0
        if trial % 3 == 0:                             # sparse cubic parts are the interesting ones
            anf[pop6 == 3] = (rng.random(int((pop6 == 3).sum())) < 0.1)
        h = mobius_xor(anf)
    cub = [m for m in range(1 << nv) if pop6[m] == 3 and mobius_xor(h)[m]]
    bound = sum(pairing_ranks(cub, nv, 3))
    supp = np.nonzero(h)[0]
    Gm = (evalm[:, supp] @ evalm[:, supp].T) % 2
    rk = gf2_rank_matrix(Gm)
    assert bound <= rk <= len(supp), (bound, rk, len(supp))
    tight += bound == len(supp)
    if trial == 0:
        assert bound == 8 == len(supp)
# negative control: the bound needs degree <= 3 (a point function has degree six)
delta = np.zeros(1 << nv, dtype=np.int64)
delta[0] = 1
cub = [m for m in range(1 << nv) if pop6[m] == 3 and mobius_xor(delta)[m]]
assert sum(pairing_ranks(cub, nv, 3)) > 1
say("   six-variable cross-check on 300 cubics: ok (%d tight), degree hypothesis control: flagged" % tight)


# ---------------------------------------------------------------- section F
say("F. table of cases: weight, zeros, t0 range, odd nonextremal lower bound, N_9 lower bound")
say("   k type  wtQ  zeros  t0_low  t0_up  w_odd>=  N9>=")
for k, typ in cases():
    wq = weight_of_type(k, typ)
    t_up = min((17 * wq - 64) // 28, 4096 - wq)
    t_low = gram_t0.get(k, 0)
    w_low = gram_odd.get(k, 0)
    n9 = (15 * wq + 64 + 31) // 32
    assert 28 * t_low + 64 + 56 * w_low <= 17 * wq
    say("   %d  %s   %4d  %4d   %4d   %4d   %3d    %4d" % (k, typ, wq, 4096 - wq, t_low, t_up, w_low, n9))

def split_slack(Q, D1, ni):
    """Four times the level-one slack 2 S_max - wt Q - 28 t0 - 64, where S_max
    is the least of three bounds on S: 9 wt Q, L1/8, and the split bound
    ||h^||_1/8 + 9 ||g - h||_1 with h = g on the slices (index bits 0..ni-1)
    that are entirely odd and carry a first digit affine in the other bits."""
    wq, t0, L1 = level1(Q, D1)
    g = Q * (1 - 2 * D1)
    best = min(L1, 72 * wq)
    nz = n - ni
    gs, ds, qs = (v.reshape(1 << nz, 1 << ni) for v in (g, D1, Q))
    aff = np.array([bool(qs[:, e].all()) and degree(ds[:, e]) <= 1 for e in range(1 << ni)])
    h = (gs * aff[None, :].astype(np.int64)).reshape(-1)
    best = min(best, int(np.abs(fwht(h)).sum()) + 72 * int(np.abs(g - h).sum()))
    return best - 4 * wq - 112 * t0 - 256, t0


say("G. level-one test on model first digits (slack = 2 S_max - wt Q - 28 t0 - 64, negative = excluded)")
say("   pencil: D_1 = Gamma_2 + c0 + ell beta, ell = e_1+...+e_2k (+ z_1) + const, beta of full rank on the other bits")
say("   k type   Y=q mod 4    Y=q+2 mod 4   bent radical   random cubic   best pencil (const, z_1 in ell, c0)")
say("            t0  slack     t0  slack     t0  slack      t0  slack      t0  slack")
neg0, survivors = 0, {}
for k, typ in cases():
    u, q = normal_form(k, typ)
    Q = q & 1
    G2 = gamma(k, 2)
    ni = 2 * k + (1 if typ == "B" else 0)
    base = (q >> 1) & 1                               # digit one of the integer q
    assert degree(base ^ G2) <= 3
    beta = np.zeros(N, dtype=np.int64)
    for j in range(ni, n - 1, 2):
        beta ^= BIT[j] * BIT[j + 1]
    models = [("Y=q", base), ("Y=q+2", base ^ 1), ("bent radical", G2 ^ beta),
              ("random cubic", G2 ^ random_poly(rng, 3))]
    row = []
    for name, D1 in models:
        assert degree(D1 ^ G2) <= 3
        s4, t0 = split_slack(Q, D1, ni)
        assert s4 % 4 == 0
        row.append("%5d %6d" % (t0, s4 // 4))
        if name == "Y=q":
            assert s4 < 0
            neg0 += 1
        elif s4 >= 0 and name != "random cubic":
            survivors.setdefault((k, typ), []).append((name, t0, s4 // 4))
    best = None
    a1b1 = BIT[0] * BIT[1]
    c0s = [("0", np.zeros(N, dtype=np.int64)), ("a1b1", a1b1)]
    if typ == "B":
        c0s.append(("a1b1(1+z1)", a1b1 * (1 - BIT[2 * k])))
    for cst in (0, 1):
        for withz in ((0, 1) if typ == "B" else (0,)):
            ell = np.full(N, cst, dtype=np.int64)
            for j in range(2 * k):
                ell = ell ^ BIT[j]
            if withz:
                ell = ell ^ BIT[2 * k]
            for c0name, c0 in c0s:
                D1 = G2 ^ c0 ^ (ell * beta)
                assert degree(D1 ^ G2) <= 3
                s4, t0 = split_slack(Q, D1, ni)
                if best is None or s4 > best[0]:
                    best = (s4, t0, cst, withz, c0name)
    if best[0] >= 0:
        survivors.setdefault((k, typ), []).append(("pencil", best[1], best[0] // 4))
    say("   %d  %s   " % (k, typ) + "  ".join(row) + "  %5d %6d  (%d, %d, %s)" % (best[1], best[0] // 4, best[2], best[3], best[4]))
say("   the model Y = q mod 4 fails level one in all %d cases" % neg0)
say("   explicit level-one survivors (model, t0, slack):")
for key in cases():
    say("     ", key, survivors.get(key, "none among the explicit models"))
assert set(survivors) == set(cases())
assert survivors[(1, "H")] == [("pencil", 496, 3456)]
assert [key for key in cases() if any(x[0] == "Y=q+2" for x in survivors[key])] == [(4, "E"), (5, "E"), (6, "H"), (6, "E")]
assert [key for key in cases() if not any(x[0] == "pencil" for x in survivors[key])] == [(6, "H")]
assert survivors[(2, "H")] == [("pencil", 480, 4416)]
# ---------------------------------------------------------------- section H
say("H. cubics vanishing on {Q = 0} and on {Q = 1} (dimension, against the gauge space)")


def span_dim(vectors):
    rows = []
    for v in vectors:
        r = 0
        for j in np.nonzero(v)[0]:
            r |= 1 << int(j)
        rows.append(r)
    return gf2_rank(rows)


MONS3 = [m for m in range(N) if POP[m] <= 3]
assert len(MONS3) == 299
rigid = []
for k, typ in cases():
    u, q = normal_form(k, typ)
    Q = q & 1
    dims = []
    for side in (0, 1):
        pts = np.nonzero(Q == side)[0]
        rows = []
        for m in MONS3:
            r = 0
            for j in np.nonzero((pts & m) == m)[0]:
                r |= 1 << int(j)
            rows.append(r)
        dims.append(299 - gf2_rank(rows))
    dq = span_dim([Q] + [Q * BIT[i] for i in range(n)])
    dq1 = span_dim([1 - Q] + [(1 - Q) * BIT[i] for i in range(n)])
    assert dims[0] >= dq and dims[1] >= dq1
    if dims[0] == dq:
        rigid.append((k, typ))
    say("   %d %s  vanishing on Q=0: %3d (Q Aff: %2d)   vanishing on Q=1: %3d ((1+Q) Aff: %2d)" % (k, typ, dims[0], dq, dims[1], dq1))
say("   T0 determines D_1 up to gauge exactly in the cases", rigid)
assert rigid == [(1, "H"), (2, "H"), (3, "H"), (3, "B")] + [c for c in cases() if c[0] >= 4]
say("all checks passed")
