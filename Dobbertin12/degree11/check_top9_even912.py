"""Exact checks for top9_even912.md: even spectral types at 912 and 904, and the
mod-eight residue test on the small exceptional configurations.

Run with assertions enabled:  python3 -B check_top9_even912.py
Self-contained; imports nothing from the repository.
"""
from fractions import Fraction as Fr
from itertools import combinations, permutations, product

if not __debug__:
    raise RuntimeError("Assertions required")

# ---------------------------------------------------------------------------
# Part A. Admissible even types at w=912 and w=904.
# ---------------------------------------------------------------------------

QUAD_WEIGHTS = {0: (0, 1024, 2048)}
for k in range(1, 6):
    QUAD_WEIGHTS[k] = (1024 - 2 ** (10 - k), 1024, 1024 + 2 ** (10 - k))

def defect_splits(w, D, b):
    """Pairs (|J|,|Z|) with D = 7w/16 + 3b/4 + |J|/2 + |Z| and |Z|>=1."""
    rest = Fr(D) - Fr(7 * w, 16) - Fr(3 * b, 4)
    out = []
    for z in range(1, 40):
        j2 = rest - z
        if j2 < 0:
            break
        if (2 * j2).denominator == 1:
            out.append((int(2 * j2), z))
    return out

def even_types(w):
    types = []
    for k in range(6):
        if k == 0 and w % 16:
            continue            # k=0 needs w divisible by 16 for even spectra
        for p in QUAD_WEIGHTS[k]:
            for D in range(380, 440, 4):
                for b in range(0, 40, 2):
                    if k == 0 and 0 < b < 8:
                        continue
                    if k > 0 and b < 2 * k + 2:
                        continue
                    if k == 1 and b == 6:
                        continue        # six points are impossible at rank two (upper952)
                    splits = defect_splits(w, D, b)
                    if not splits:
                        continue
                    for c in range(76, 140, 4):        # c is 0 mod 4 for even spectra
                        e = 3 * c                      # e = 3c+4z1 >= 3c
                        if k == 0:
                            cap = 1920 - 4 * D if p == 0 else 1920 - Fr(7 * D, 2) - Fr(p, 4)
                            if e > cap:
                                continue
                        elif p == 512:
                            assert k == 1
                            # no linear structure: D+e/4 > 448 with e>=240 (nine-flat c>=80)
                            assert D + 60 > 448
                            if c < 100 or 84 * D + 65 * c > 41216:
                                continue
                            if 84 * D + 67 * c > 41216 and 497 * D + 390 * c > 243712:
                                continue
                        else:
                            # ordinary bound; no linear structure once D+60 > 480-p/16
                            assert D + 60 > 480 - Fr(p, 16) or 1920 - Fr(7 * D, 2) - Fr(p, 4) < 240
                            floor_c = {1: 94, 2: 96, 3: 96, 4: 96, 5: 96}[k]
                            if c < floor_c or e > 1920 - Fr(7 * D, 2) - Fr(p, 4):
                                continue
                        types.append((k, p, D, c, b, tuple(splits)))
    return types

for w in (912, 904):
    ts = even_types(w)
    summary = {}
    for k, p, D, c, b, sp in ts:
        summary.setdefault((k, p, D), set()).add((c, b, sp))
    print('w', w, 'even types (k,p,D): c values; b with (|J|,|Z|) splits')
    for key in sorted(summary):
        cs = sorted({c for c, b, sp in summary[key]})
        bs = sorted({(b, sp) for c, b, sp in summary[key]})
        print('  ', key, 'c', cs)
        for b, sp in bs:
            print('       b', b, 'splits', list(sp))
    if w == 912:
        keys = set(summary)
        assert keys == {(0, 0, D) for D in range(400, 424, 4)} | \
            {(0, 1024, D) for D in (400, 404, 408)} | \
            {(1, 512, 404), (1, 512, 408), (2, 768, 408)}, keys
    else:
        keys = set(summary)
        assert keys == {(1, 512, 400), (1, 512, 404), (1, 512, 408),
                        (2, 768, 404), (2, 768, 408)}, keys

# k=0, p=1024 at 912 (upper712 empty-section arguments with the 912 numbers):
# e <= 1664-7D/2 <= 264. If c<=84 then C has full span, c>=80, an empty nine-flat,
# and z1>=8 since 1664-7D/2-e >= 48 fails; then e>=3*80+32=272>264.
# If c=88 then e=264, z1=0, D=400, an empty nine-flat exists and the cost fails.
cases = 0
for D in (400, 404, 408):
    for c in (76, 80, 84, 88):
        for z1 in range(0, 40):
            e = 3 * c + 4 * z1
            if e > 1664 - Fr(7 * D, 2):
                continue
            cases += 1
            if c == 76:
                continue        # c>=80 by the two contractions result (full span for c<=84)
            assert z1 < 8       # z1>=8 would give e>=3*80+32=272>264
            if c == 88:
                assert 88 ** 2 + 2047 * 64 < 2048 * 88    # a magnitude >=12, a side <=38
            assert 1664 - Fr(7 * D, 2) - e < 48            # cost of the empty nine-flat
assert cases > 0
print('k=0, p=1024 at 912: every (D,c,z1) contradicts the empty nine-flat cost or c>=80')

# k=0, p=0 at 912: for c<=88 an empty nine-flat exists and its cost needs z1>=8;
# c=76 is impossible. The remaining (D,c) with e=3c+4z1<=1920-4D:
p0 = set()
for D in range(400, 424, 4):
    for c in range(76, 108, 4):
        if c == 76:
            continue
        for z1 in range(0, 60):
            e = 3 * c + 4 * z1
            if e > 1920 - 4 * D:
                continue
            if c <= 88 and z1 < 8:
                assert 960 - 2 * D - Fr(e, 2) < 128       # cost of the empty nine-flat
                continue
            p0.add((D, c))
assert max(D for D, c in p0) == 412 and {c for D, c in p0} == set(range(80, 108, 4))
print('k=0, p=0 at 912: (D,c) left', sorted(p0))

# Rank four at 912: the ordinary even inequality x^2+4|v|-(x mod 2)-4xv >= 0.
zero = set()
for x, v in product(range(-64, 65), (-1, 0, 1)):
    sl = x * x + 4 * abs(v) - (x % 2) - 4 * x * v
    assert sl >= 0 and sl % 4 == 0
    if sl == 0:
        zero.add((x, v))
assert zero == {(0, 0), (1, 0), (-1, 0)} | {(m * v, v) for v in (-1, 1) for m in (1, 2, 3)}
for c, z1 in [(96, z) for z in range(4)] + [(100, 0)]:
    e = 3 * c + 4 * z1
    total = 7680 - 14 * 408 - 768 - 4 * e
    assert total == (48 - 16 * z1 if c == 96 else 0)
assert 1200 - 4 * (3 * 100 + 4) < 0 and 1200 - 4 * (3 * 104) < 0
print('k=2, p=768, D=408 at 912: total slack 48-16z1 (c=96) or 0 (c=100);',
      'zero-slack states', sorted(zero))

# ---------------------------------------------------------------------------
# Part B. The mod-eight residue test. H=hat T/8, H(0)=w/8, sum H^2=32w,
# H = (1/2) hat(3*1_S+2*1_J+4*1_Z) mod 8, T=1 on J and T=0 on S,Z.
# ---------------------------------------------------------------------------

def fwht(a):
    b = list(a)
    k = 1
    while k < len(b):
        for i in range(0, len(b), 2 * k):
            for j in range(i, i + k):
                b[j], b[j + k] = b[j] + b[j + k], b[j] - b[j + k]
        k *= 2
    return b

def small_sets(j, z, J=(), Z=(), d=2, S=(0, 1, 2, 3)):
    """Each new point lies in the current span or is the next basis vector."""
    if j == z == 0:
        yield J, Z, d
        return
    for x in range(1, (1 << d) + 1):
        if x in S + J + Z:
            continue
        dim = max(d, x.bit_length())
        if z:
            yield from small_sets(j, z - 1, J, Z + (x,), dim, S)
        else:
            yield from small_sets(j - 1, z, J + (x,), Z, dim, S)

def residues(S, J, Z, d):
    N = 1 << d
    W = fwht([3 * (i in S) + 2 * (i in J) + 4 * (i in Z) for i in range(N)])
    assert all(x % 2 == 0 for x in W)
    return [(x // 2) % 8 for x in W]

def bmin(psi, h):
    """min of H^2+2 psi H over integers H = h mod 8 (attained with |H|<=|psi|+8)."""
    lim = abs(psi) + 16
    return min(H * H + 2 * psi * H for H in range(-lim, lim + 1) if (H - h) % 8 == 0)

def floor_bound(S, J, Z, d, w, psi=None, perp=0):
    """Lower bound for the sum of H^2 over {a: a.perp=0} (perp=0: all a)."""
    N = 1 << d
    h = residues(S, J, Z, d)
    H0 = w // 8
    assert h[0] == H0 % 8
    inP = [bin(i & perp).count('1') % 2 == 0 for i in range(N)]
    if psi is None:
        psi = [4 - x for x in h]
    psi = [p if inP[i] else 0 for i, p in enumerate(psi)]
    B = [bmin(psi[i], h[i]) if inP[i] else 0 for i in range(N)]
    Q = fwht(psi)
    known = set(S) | set(J) | set(Z)
    cap = sum(Q[i] for i in J) + sum(max(0, Q[i]) for i in range(N) if i not in known)
    # the zero frequency is exact: replace its bound by H0^2+2 psi0 H0
    return H0 * H0 + 2 * psi[0] * H0 - B[0] + (2048 // N) * sum(B) - 2 * (256 // N) * cap

def greedy(S, J, Z, d, w):
    """Deterministic integer coordinate ascent on psi from the default."""
    N = 1 << d
    psi = [4 - x for x in residues(S, J, Z, d)]
    cur = floor_bound(S, J, Z, d, w, psi)
    improved = True
    while improved and cur <= 32 * w:
        improved = False
        for i in range(N):
            for delta in (-4, 4, -2, 2, -1, 1, -8, 8):
                p = psi[:]
                p[i] += delta
                v = floor_bound(S, J, Z, d, w, p)
                if v > cur:
                    psi, cur, improved = p, v, True
    return cur

S4 = (0, 1, 2, 3)
S8 = (0, 1, 2, 3, 4, 5, 8, 9)
S10 = (0, 1, 2, 4, 8, 16, 3, 5, 6, 31)

# Consistency with upper712 at w=920, D=408, rank two: 188 lists, all excluded.
n920 = 0
for z in (1, 2):
    for J, Z, d in small_sets(5 - 2 * z, z, d=2, S=S4):
        n920 += 1
        assert floor_bound(S4, J, Z, d, 920) > 32 * 920
assert n920 == 188
print('w=920 D=408 rank two: 188 lists excluded, as in upper712')

# Exceptional sets of rank two. b=4: a translate of V (upper952). b=8: one class.
def rank(vs):
    piv = {}
    for v in vs:
        while v:
            hb = v.bit_length() - 1
            if hb in piv:
                v ^= piv[hb]
            else:
                piv[hb] = v
                break
    return len(piv)

def gram_rank(S, d):
    rows = [0] * d
    for i in range(d):
        for j in range(d):
            if i != j and sum((s >> i) & (s >> j) & 1 for s in S) % 2:
                rows[i] |= 1 << j
    return rank(rows)

def canon(S, d):
    best = None
    for p0 in S:
        rest = [s ^ p0 for s in S if s != p0]
        for basis in permutations(rest, d):
            if rank(basis) < d:
                continue
            tab = {0: 0}
            for i, bv in enumerate(basis):
                tab.update({x ^ bv: y | (1 << i) for x, y in list(tab.items())})
            img = tuple(sorted(tab[s] for s in [0] + rest))
            if best is None or img < best:
                best = img
    return best

classes8 = set()
count8 = 0
for d in (3, 4):          # d<=(b+2k-2)/2=4 by isotropy of the radical
    for rest in combinations(range(1, 1 << d), 7):
        S = (0,) + rest
        x = 0
        for s in S:
            x ^= s
        if x or rank(rest) < d or gram_rank(S, d) != 2:
            continue
        count8 += 1
        classes8.add(canon(S, d))
assert classes8 == {S8}
print('b=8, rank two:', count8, 'sets through zero, one affine class', S8)

def test(label, S, d0, pairs, w, expect_lists, embedded=None, use_greedy=True):
    total = 0
    left = []
    for j, z in pairs:
        for J, Z, d in small_sets(j, z, d=d0, S=S):
            total += 1
            if floor_bound(S, J, Z, d, w) > 32 * w:
                continue
            if use_greedy and greedy(S, J, Z, d, w) > 32 * w:
                continue
            if embedded and (J, Z) in embedded:
                assert floor_bound(S, J, Z, d, w, embedded[(J, Z)]) > 32 * w
                continue
            left.append((J, Z, d))
    assert total == expect_lists, (label, total)
    print(label, 'lists', total, 'not excluded', len(left))
    return left

left = test('912 k=1 D=404 b=4 |J|+2|Z|=4:', S4, 2, [(2, 1), (0, 2)], 912, 24)
assert sorted(left) == [((), (4, 5), 3), ((), (4, 6), 3), ((), (4, 7), 3)]
for J, Z, d in left:
    s = Z[0] ^ Z[1]
    assert s in (1, 2, 3)              # the pair differs by a vector of V
    fl = floor_bound(S4, J, Z, d, 912, perp=s)
    assert fl == 27776 and (32 * 912 - fl) // 16 == 88 and 88 < 256
print('  the three lists have Z={z,z+s}, s in V, and perpendicular floor 27776:',
      'the derivative of T along s has quotient weight at most 88, hence zero')

test('904 k=1 D=400 b=4 |J|+2|Z|=3:', S4, 2, [(1, 1)], 904, 4)
test('904 k=1 D=404 b=10 |J|+2|Z|=2:', S10, 5, [(0, 1)], 904, 23)
test('904 k=1 D=404 b=8 |J|+2|Z|=5:', S8, 4, [(3, 1), (1, 2)], 904, 24120)
PSI_LAST = [2, 0, 0, -2, 0, -2, -2, 0, 0, 0, 0, -4, 0, -4, -4, 0, 0, 0, 0, -4, 0, -4, -4, 0,
            0, -2, -2, -4, -2, -4, -4, -2, 6, 4, 4, 2, 4, 2, 2, 4, 4, 4, 4, 0, 4, 0, 0, 4,
            4, 4, 4, 0, 4, 0, 0, 4, 4, 2, 2, 0, 2, 0, 0, 2]
test('912 k=1 D=408 b=10 |J|+2|Z|=3:', S10, 5, [(1, 1)], 912, 538,
     embedded={((7,), (32,)): PSI_LAST})
test('912 k=1 D=408 b=8 |Z|=3, J empty:', S8, 4, [(0, 3)], 912, 1160)
left22 = test('912 k=1 D=408 b=8 |J|=2, |Z|=2 (default multiplier only):', S8, 4, [(2, 2)], 912, 22960,
              use_greedy=False)

# Controls: the test is not a filter that passes everything. Lists survive at
# 912 with D=404 (three) and with b=8, |J|=|Z|=2 (many), as printed above.
assert len(left) == 3 and len(left22) > 0
print('All checks passed')
