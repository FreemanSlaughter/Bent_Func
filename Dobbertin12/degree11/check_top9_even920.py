"""Exact checks for top9_even920.md: the double contraction along the image of a
rank-two Xi vanishes, and the two costs that then exclude w=920.

Run with assertions enabled:  python3 -B check_top9_even920.py
The script is self-contained and imports nothing from the repository.
"""
import random
from fractions import Fraction as Fr
from itertools import combinations, product

if not __debug__:
    raise RuntimeError("Assertions required")

N = 11
FULL = (1 << N) - 1

# ---------------------------------------------------------------------------
# Part 1. The squarefree algebra over F2. A form is a frozenset of monomials,
# each monomial a bitmask. Products of overlapping monomials vanish.
# ---------------------------------------------------------------------------

def add(f, g):
    return frozenset(f ^ g)

def mul(f, g):
    out = set()
    for a in f:
        for b in g:
            if a & b == 0:
                out ^= {a | b}
    return frozenset(out)

def contract(w, f):
    """i_w f for a vector w (bitmask) and a form f."""
    out = set()
    for m in f:
        s = m & w
        while s:
            low = s & -s
            out ^= {m ^ low}
            s ^= low
    return frozenset(out)

def bits(m):
    return [i for i in range(N) if m >> i & 1]

TRIPLES = [sum(1 << i for i in t) for t in combinations(range(N), 3)]

def partitions(k):
    """All sets of k pairwise disjoint triples, listed once each."""
    out = []
    def rec(start_mask, chosen, used):
        if len(chosen) == k:
            out.append(tuple(chosen))
            return
        for t in TRIPLES:
            if t & used:
                continue
            if chosen and t <= chosen[-1]:
                continue
            rec(start_mask, chosen + [t], used | t)
    rec(0, [], 0)
    return out

PART2 = partitions(2)
PART3 = partitions(3)
assert len(PART2) == 4620 and len(PART3) == 15400   # 462*10 and 55*280

def divpow(A, k):
    """Divided power of a three-form: parity of partitions into k triples of A.
    Sparse forms use combinations of their monomials, dense ones the list of
    all partitions. Both methods are compared on random forms below."""
    out = set()
    if len(A) < 40:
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
    parts = PART2 if k == 2 else PART3
    for p in parts:
        if all(t in A for t in p):
            out ^= {sum(p)}
    return frozenset(out)

def divpow_parts(A, k):
    out = set()
    for p in (PART2 if k == 2 else PART3):
        if all(t in A for t in p):
            out ^= {sum(p)}
    return frozenset(out)

def radical(Om):
    """Vectors h with i_h Om = 0, as a basis of bitmasks."""
    # i_h Om is linear in h; find the kernel of h -> i_h Om on unit vectors.
    cols = [contract(1 << i, Om) for i in range(N)]
    keys = sorted(set().union(*cols)) if any(cols) else []
    idx = {m: j for j, m in enumerate(keys)}
    vecs = [sum(1 << idx[m] for m in c) for c in cols]
    piv = {}
    null = []
    for i, v in enumerate(vecs):
        comb = 1 << i
        while v:
            hb = v.bit_length() - 1
            if hb in piv:
                pv, pc = piv[hb]
                v ^= pv
                comb ^= pc
            else:
                piv[hb] = (v, comb)
                break
        if v == 0:
            null.append(comb)
    return null

def xi_rank(Om):
    """Rank of the alternating matrix dual to a nine-form on eleven bits."""
    rows = [0] * N
    for m in Om:
        i, j = bits(FULL ^ m)
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
    piv = {}
    for r in rows:
        while r:
            hb = r.bit_length() - 1
            if hb in piv:
                r ^= piv[hb]
            else:
                piv[hb] = r
                break
    return len(piv)

def rand_form(deg, p, rng, n=N):
    return frozenset(sum(1 << i for i in t)
                     for t in combinations(range(n), deg) if rng.random() < p)

def linear_change(A, M):
    """Substitute x_i -> sum_j M[i][j] x_j in the form A (exterior products)."""
    lin = [frozenset(1 << j for j in range(N) if M[i] >> j & 1) for i in range(N)]
    out = frozenset()
    for m in A:
        f = frozenset({0})
        for i in bits(m):
            f = mul(f, lin[i])
        out = add(out, f)
    return out

def rand_invertible(rng):
    while True:
        M = [rng.getrandbits(N) for _ in range(N)]
        piv = {}
        ok = True
        for r in M:
            while r:
                hb = r.bit_length() - 1
                if hb in piv:
                    r ^= piv[hb]
                else:
                    piv[hb] = r
                    break
            if r == 0:
                ok = False
                break
        if ok:
            return M

rng = random.Random(20270102)

# The two methods for divided powers agree (random forms of both densities).
for _ in range(30):
    A = rand_form(3, rng.choice((0.05, 0.1, 0.2)), rng)
    if len(A) < 40:
        for k in (2, 3):
            assert divpow(A, k) == divpow_parts(A, k)

# (L3) Algebraic identities on random dense forms (sanity checks of the rules
# used in the proof; the proof itself is algebraic and general).
ident = 0
for _ in range(40):
    A = rand_form(3, 0.5, rng)
    A2, A3 = divpow(A, 2), divpow(A, 3)
    for _ in range(3):
        w, h1, h2 = (rng.getrandbits(N) for _ in range(3))
        f = rand_form(rng.randint(1, 4), 0.3, rng)
        g = rand_form(rng.randint(1, 4), 0.3, rng)
        assert contract(w, mul(f, g)) == add(mul(contract(w, f), g), mul(f, contract(w, g)))
        assert contract(w, A2) == mul(contract(w, A), A)
        assert contract(w, A3) == mul(contract(w, A), A2)
        P1, P2 = contract(h1, A), contract(h2, A)
        ell = contract(h2, P1)
        assert contract(h2, contract(h1, A3)) == add(mul(ell, A2), mul(mul(P1, P2), A))
        lhs = mul(add(mul(ell, A2), mul(mul(P1, P2), A)), contract(w, A))
        rhs = add(add(mul(ell, contract(w, A3)), mul(P2, contract(w, mul(P1, A2)))),
                  mul(contract(w, P1), mul(P2, A2)))
        assert lhs == rhs
        ident += 1
print("L3 identities checked on", ident, "random dense triples (A,w,h1,h2)")

# (L1) Random cubic forms with rank-two Xi: the double contraction along the
# radical vanishes. Sparse samples plus random linear changes of them.
rank2 = 0
control_hits = 0
nonzero_A3 = 0
dense_rank2 = 0
# An instance is nontrivial when no nonzero vector of V annihilates A. Otherwise
# l=0 for a trivial reason (i_h i_h A=0 and contraction is linear in h).
nontrivial = 0
nontrivial_images = 0
for trial in range(6000):
    k = rng.randint(3, 14)
    A = frozenset(rng.sample(TRIPLES, k))
    A3 = divpow(A, 3)
    if not A3:
        continue
    nonzero_A3 += 1
    rad = radical(A3)
    rk = xi_rank(A3)
    assert (rk == 2) == (len(rad) == 2) and (rk != 2) == (len(rad) == 0)
    if rk != 2:
        continue
    rank2 += 1
    h1, h2 = rad
    ell = contract(h2, contract(h1, A))
    assert ell == frozenset()
    if all(contract(h, A) for h in (h1, h2, h1 ^ h2)):
        nontrivial += 1
    # control: a second direction outside the radical usually gives l != 0
    w = rng.getrandbits(N)
    if w not in (0, h1, h2, h1 ^ h2) and contract(w, contract(h1, A)):
        control_hits += 1
    if rank2 <= 60:
        M = rand_invertible(rng)
        B = linear_change(A, M)
        B3 = divpow(B, 3)
        assert xi_rank(B3) == 2
        g1, g2 = radical(B3)
        assert contract(g2, contract(g1, B)) == frozenset()
        if all(contract(g, B) for g in (g1, g2, g1 ^ g2)):
            nontrivial_images += 1
        if len(B) > 20:
            dense_rank2 += 1
assert rank2 >= 1000 and dense_rank2 >= 20 and control_hits >= 100
assert nontrivial >= 400 and nontrivial_images >= 15
print("L1 nonzero third powers", nonzero_A3, "rank two", rank2,
      "and", dense_rank2, "dense images: double contraction zero in all;",
      "control with one direction outside the radical nonzero in", control_hits)
print("L1 nontrivial (no nonzero vector of V annihilates A):", nontrivial,
      "of the rank-two forms and", nontrivial_images, "of the 60 images")

# (L2) Full solution spaces. For R on nine bits with R^[3] nonzero and P with
# P R^[2]=0, solve P Q R + l R^[2] = 0 for all (Q,l) with Q R^[2]=0 and check
# that l=0 on the whole solution space. Negative control: without Q R^[2]=0.
def vec(form, index):
    return sum(1 << index[m] for m in form)

def nullspace(cols):
    piv = {}
    null = []
    for k, c in enumerate(cols):
        comb = 1 << k
        while c:
            hb = c.bit_length() - 1
            if hb in piv:
                pc, pcomb = piv[hb]
                c ^= pc
                comb ^= pcomb
            else:
                piv[hb] = (c, comb)
                break
        if c == 0:
            null.append(comb)
    return null

n9 = 9
PAIRS9 = [sum(1 << i for i in t) for t in combinations(range(n9), 2)]
SEVEN9 = [sum(1 << i for i in t) for t in combinations(range(n9), 7)]
EIGHT9 = [sum(1 << i for i in t) for t in combinations(range(n9), 8)]
i7 = {m: j for j, m in enumerate(SEVEN9)}
i8 = {m: j for j, m in enumerate(EIGHT9)}
LIN9 = [frozenset({1 << i}) for i in range(n9)]

def divpow9(R, k):
    Rl = sorted(R)
    out = set()
    if k == 2:
        for a, b in combinations(Rl, 2):
            if a & b == 0:
                out ^= {a | b}
    else:
        for a, b, c in combinations(Rl, 3):
            if a & b == 0 and (a | b) & c == 0:
                out ^= {a | b | c}
    return frozenset(out)

tested = 0
sol_dims = []
neg_hits = 0
while tested < 150:
    R = rand_form(3, rng.choice((0.2, 0.35, 0.5)), rng, n9)
    if divpow9(R, 3) != frozenset({(1 << n9) - 1}):
        continue
    R2 = divpow9(R, 2)
    ker = nullspace([vec(mul(frozenset({p}), R2), i8) for p in PAIRS9])
    KR = [frozenset(PAIRS9[j] for j in range(36) if comb >> j & 1) for comb in ker]
    assert len(KR) >= 27
    P = frozenset()
    while not P:
        for f in KR:
            if rng.random() < 0.5:
                P = add(P, f)
    PR = mul(P, R)
    lr2 = [vec(mul(LIN9[i], R2), i7) for i in range(n9)]
    cols = [vec(mul(PR, f), i7) for f in KR] + lr2
    sols = nullspace(cols)
    d = len(KR)
    assert all((s >> d) == 0 for s in sols)        # l vanishes on all solutions
    sol_dims.append(len(sols))
    # negative control: drop Q R^[2]=0, let Q be any two-form
    cols2 = [vec(mul(PR, frozenset({p})), i7) for p in PAIRS9] + lr2
    if any((s >> 36) != 0 for s in nullspace(cols2)):
        neg_hits += 1
    tested += 1
assert min(sol_dims) >= 1          # Q=P always solves, with l=0
assert neg_hits >= 1
print("L2 tested", tested, "pairs (R,P): l=0 on solution spaces of dimension",
      min(sol_dims), "to", max(sol_dims), "; control without QR^[2]=0 finds l!=0 in",
      neg_hits, "cases")

# ---------------------------------------------------------------------------
# Part 2. Pointwise inequalities of the p=512 comparison (upper712.md).
# ---------------------------------------------------------------------------

# One table of coefficients serves the pointwise checks here and the summation
# in Part 3, so a change in one place changes both.
K_RR, K_YY, K_YR, K_E, K_C = 14, 2, 12, 284, 780      # fibre slack
K_V, K_L, K_XX, K_XV = 256, 43, 71, 284               # spectral slack
K_EX, K_EG, K_EXG = 7, 64, 48                         # spectral, even x
# Projection (upper712.md): sum[r,r]=sum o x^2/2, sum[y,y]=32 sum o g^2 and
# sum[y,r]=4 sum o xg. So the fibre brackets cancel the even-x spectral terms.
assert 2 * K_EX == K_RR and K_EG == 32 * K_YY and K_EXG == 4 * K_YR

def fibre_slack4(sig, G):
    """Four times the fibre slack -(14[r,r]-2[y,y]+12[y,r]-284e'+780c')."""
    y = [s * (4 * g - 1) for s, g in zip(sig, G)]
    def br4(a, b):
        return 4 * sum(i * j for i, j in zip(a, b)) - sum(a) * sum(b)
    c = sum(g % 2 for g in G)
    e = sum(g * (4 - g) for g in G)
    return -(K_RR * br4(sig, sig) - K_YY * br4(y, y) + K_YR * br4(y, sig)
             - 4 * K_E * e + 4 * K_C * c), c

states = 0
pos_visits = 0
FIB = None       # exact minimum of slack/c' over positive fibres with c'>0
for sig in product((1, -1), repeat=4):
    prod_sign = sig[0] * sig[1] * sig[2] * sig[3]
    for G in product(range(5), repeat=4):
        s4, c = fibre_slack4(sig, G)
        assert s4 >= 0
        if prod_sign == 1:
            pos_visits += 1
            if c > 0:
                r = Fr(s4, 4 * c)
                FIB = r if FIB is None else min(FIB, r)
        states += 1
assert states == 16 * 625 and pos_visits == 8 * 625
assert FIB == 24
# negative control: 25 per odd entry fails on some positive fibre
assert any(fibre_slack4(sig, G)[0] < 4 * 25 * fibre_slack4(sig, G)[1]
           for sig in product((1, -1), repeat=4) if sig[0] * sig[1] * sig[2] * sig[3] == 1
           for G in product(range(5), repeat=4))
print("Fibres:", states, "states; slack >= 0, and >= 24c' on positive products;",
      "constant 25 fails (control)")

def spec_slack(x, v):
    g = x - 2 * v
    o = int(x % 2 == 0)
    b = (o * (-K_EX * x * x + K_EG * g * g - K_EXG * x * g) + K_L * (1 - o)
         - K_XX * x * x + K_XV * x * v)
    return K_V * abs(v) - b

def hval4(x):
    """Four times h: h=1 for odd x (on L) and h=x^2/4 for even x."""
    return 4 if x % 2 else x * x

# h is x^2/4 off L, so hval4 must be exactly x^2 there (it enters Part 3).
H_EVEN = Fr(hval4(2), 4)
assert all(hval4(x) == H_EVEN * x * x for x in range(-64, 65, 2))
spos = 0
SPEC = None      # exact minimum of slack/(h-|v|) over states with h>|v|
for x, v in product(range(-64, 65), (-1, 0, 1)):
    s = spec_slack(x, v)
    assert s >= 0
    d4 = hval4(x) - 4 * abs(v)
    if d4 > 0:
        r = Fr(4 * s, d4)
        SPEC = r if SPEC is None else min(SPEC, r)
    # if h<=|v| the bound s>=28(h-|v|) follows from s>=0
    spos += 1
assert spos == 129 * 3
assert SPEC == 28
assert any(4 * spec_slack(x, v) < 29 * (hval4(x) - 4 * abs(v))
           for x, v in product(range(-64, 65), (-1, 0, 1)))
print("Spectral:", spos, "states with |x|<=64; slack >= 28(h-|v|); constant 29 fails (control)")

# ---------------------------------------------------------------------------
# Part 3. Summation identity and the two costs at w=920.
# ---------------------------------------------------------------------------

def total_slack(D, c, e):
    # -(fibre sums) + (spectral sums) after the projected terms cancel:
    # 284e-780c + 256*sum|v| - 43*|L| + 71*sum x^2 - 284*sum xv
    sumv = Fr(1024) + Fr(D, 2)
    sumxv = 128 + 4 * D + e
    return K_E * e - K_C * c + K_V * sumv - K_L * 512 + K_XX * 4096 - K_XV * sumxv

for D, c, e in product(range(380, 440, 4), range(76, 130, 2), range(200, 420, 7)):
    assert total_slack(D, c, e) == 12 * (41216 - 84 * D - 65 * c)
slack = total_slack(412, 100, 300)
assert slack == 1296
pos_cost = FIB * 100
sum_h = 512 * Fr(hval4(1), 4) + H_EVEN * Fr(4096 - 1024, 4)
neg_cost = SPEC * (sum_h - (1024 + Fr(412, 2)))
assert sum_h == 1280 and pos_cost == 2400 and neg_cost == 1400
assert pos_cost > slack and neg_cost > slack
print("Total slack at D=412,c=100:", slack, "; positive products cost >=", pos_cost,
      "; negative products cost >=", neg_cost)

# Projection identity behind sum_L x^2 = sum_F S_F^2/2, checked exactly on random
# integer functions: sum over fibres of [f1,f2] equals the sum of
# hat f1 hat f2 / 2048 off the annihilator of V.
def wht(f):
    a = list(f)
    h = 1
    while h < len(a):
        for i in range(0, len(a), 2 * h):
            for j in range(i, i + h):
                a[j], a[j + h] = a[j] + a[j + h], a[j] - a[j + h]
        h *= 2
    return a

for _ in range(5):
    V = [0, 0, 0, 0]
    while True:
        h1, h2 = rng.randrange(1, 2048), rng.randrange(1, 2048)
        if h1 != h2:
            break
    V = [0, h1, h2, h1 ^ h2]
    f1 = [rng.choice((1, -1)) for _ in range(2048)]
    f2 = [rng.randint(-9, 9) for _ in range(2048)]
    F1, F2 = wht(f1), wht(f2)
    seen = set()
    lhs = Fr(0)
    for x0 in range(2048):
        if x0 in seen:
            continue
        fib = [x0 ^ h for h in V]
        seen.update(fib)
        a = [f1[z] for z in fib]
        b = [f2[z] for z in fib]
        lhs += Fr(4 * sum(i * j for i, j in zip(a, b)) - sum(a) * sum(b), 4)
    def perp(a):
        return bin(a & h1).count('1') % 2 == 0 and bin(a & h2).count('1') % 2 == 0
    rhs = Fr(sum(F1[a] * F2[a] for a in range(2048) if not perp(a)), 2048)
    assert lhs == rhs
    S2 = sum(sum(f1[x0 ^ h] for h in V) ** 2 for x0 in range(2048)) // 4
    assert Fr(sum(F1[a] ** 2 for a in range(2048) if perp(a)), 2048) == Fr(S2, 4)
print("Projection identities checked exactly on 5 random (V,f1,f2)")
print("All checks passed")
