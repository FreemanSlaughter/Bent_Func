"""Degree nine, weight 648: exact checks for nine648.md.  Requires NumPy 2+.

Every assertion is an integer statement.  The exhaustive parts are
  * all quadratic corrections of delta(x)+delta(y) on every affine flat of six bits,
  * all quadratic corrections of delta(x) on every affine flat of three bits,
  * the weight enumerator of RM(3,6) through the MacWilliams identity.
Random ten- and nine-bit words cross-check the reduction formulas by direct summation.
"""
import sys
from itertools import combinations, product
from math import comb
import numpy as np

W = int(sys.argv[1]) if __name__ == "__main__" and len(sys.argv) > 1 else 648


def wh(f):
    f = np.asarray(f)
    assert f.dtype.kind == 'i', f.dtype      # an unsigned sign array would wrap -1 to 255
    a = f.astype(np.int64)
    i = 1
    while i < a.size:
        u = a.reshape(-1, 2, i)
        x, y = u[:, 0].copy(), u[:, 1].copy()
        u[:, 0] = x + y
        u[:, 1] = x - y
        i *= 2
    return a


# ---------------------------------------------------------------- variance
def fails(N, weight, peak, j=3):
    """Variance comparison with the gap (N/2^j, N/2^(j-1)) of quadratic sign sums.
    True means that no word of degree at most three on N points with this weight
    has all nonconstant Walsh magnitudes at most peak."""
    t = (N - 2 * weight) ** 2
    a, b = N >> j, N >> (j - 1)
    return (t - a * N) * (b * N - t) + N * (N - a) * (N - b) > peak ** 2 * (N * N - t)


def variance_holds(f):
    """Direct check of the inequality behind `fails` on an actual word (all gaps)."""
    N = f.size
    n = N.bit_length() - 1
    F = wh(1 - 2 * f)
    peak = int(abs(F[1:]).max())
    return all(not fails(N, int(f.sum()), peak, j) for j in range(1, n // 2 + 1))


# ---------------------------------------------------------------- flats
def subspaces(n, d):
    """All d-dimensional subspaces of F_2^n by reduced echelon bases."""
    out = []
    for piv in combinations(range(n), d):
        free = []
        for i, p in enumerate(piv):
            free.append([c for c in range(p) if c not in piv])
        slots = [(i, c) for i in range(d) for c in free[i]]
        for bits in range(1 << len(slots)):
            basis = [1 << p for p in piv]
            for s, (i, c) in enumerate(slots):
                if bits >> s & 1:
                    basis[i] |= 1 << c
            out.append(tuple(basis))
    return out


def span(basis):
    s = [0]
    for b in basis:
        s += [v ^ b for v in s]
    return s


def flats(n, d):
    """Every affine flat of dimension d in F_2^n as an ordered point list.
    The order is an affine parametrization by d bits."""
    for basis in subspaces(n, d):
        S = span(basis)
        seen = set()
        for off in range(1 << n):
            if off in seen:
                continue
            pts = [off ^ v for v in S]
            seen.update(pts)
            yield pts


def quadratics(d):
    """Truth tables (as uint64 bit masks) of all words of degree at most two on d bits."""
    assert d <= 6
    p = np.arange(1 << d)
    gens = [np.ones(1 << d, dtype=np.uint64)]
    gens += [((p >> i) & 1).astype(np.uint64) for i in range(d)]
    gens += [((p >> i) & (p >> j) & 1).astype(np.uint64) for i, j in combinations(range(d), 2)]
    weights = np.uint64(1) << np.arange(1 << d, dtype=np.uint64)
    masks = [np.uint64((g * weights).sum()) for g in gens]
    arr = np.zeros(1, dtype=np.uint64)
    for m in masks:
        arr = np.concatenate([arr, arr ^ m])
    assert arr.size == 1 << (1 + d + comb(d, 2))
    return arr


def coset_sums(base, n):
    """For a word base on n bits: the set of sign sums of base+Q over every affine flat of
    each dimension and every Q of degree at most two.  Returns {codimension: set}."""
    out = {}
    for d in range(n, -1, -1):
        Q = quadratics(d) if d >= 1 else None
        sums = set()
        seen = set()
        for pts in flats(n, d):
            g = 0
            for i, pt in enumerate(pts):
                g |= int(base[pt]) << i
            if g in seen:
                continue
            seen.add(g)
            if d == 0:
                sums.add(1 - 2 * g)
                continue
            wts = np.bitwise_count(Q ^ np.uint64(g)).astype(np.int64)
            sums.update(((1 << d) - 2 * np.unique(wts)).tolist())
        out[n - d] = sums
    return out


p6 = np.arange(64)
G6 = ((p6 % 8 == 0) ^ (p6 // 8 == 0)).astype(np.int64)      # delta(x)+delta(y)
p3 = np.arange(8)
D3 = (p3 == 0).astype(np.int64)                               # delta(x)

S6 = coset_sums(G6, 6)
S3 = coset_sums(D3, 3)

# The six-bit coset itself: both weights are at least 14, and all weights are even.
assert max(S6[0]) == 36 and min(S6[0]) == -36
assert all(s % 4 == 0 for s in S6[0])
assert all(s % 4 == 0 for s in S6[1] | S6[2])               # even weight in dimension >= 4


def sums_triples(extra):
    """Sign sums of delta(x)+delta(y)+R, R quadratic or lower, with `extra` bits
    beyond the six triple bits: 2^(extra-k) s with k pairs, coupling rank l <= extra-2k."""
    out = {0: {(None, None, 0)}}
    for k in range(extra // 2 + 1):
        for l in range(min(6, extra - 2 * k) + 1):
            for s in S6[l]:
                out.setdefault((1 << (extra - k)) * s, set()).add((k, l, s))
    return out


def sums_delta(extra):
    """Sign sums of delta(x)+R on three triple bits and `extra` further bits."""
    out = {0: {(None, None, 0)}}
    for k in range(extra // 2 + 1):
        for l in range(min(3, extra - 2 * k) + 1):
            for s in S3[l]:
                out.setdefault((1 << (extra - k)) * s, set()).add((k, l, s))
    return out


T10 = sums_triples(4)       # second ten-bit section of the disjoint-triples type
T9 = sums_triples(3)        # second nine-bit section inside a ten-bit section
D9 = sums_delta(6)          # nine-bit words delta(x)+quadratic

# ------------------------------------------------- direct cross-checks of the reductions
rng = np.random.default_rng(648)


def random_quadratic(n, rng, density):
    x = np.arange(1 << n)
    f = np.zeros(1 << n, dtype=np.int64)
    if rng.random() < 0.5:
        f ^= 1
    for i in range(n):
        if rng.random() < 0.5:
            f ^= (x >> i) & 1
    for i, j in combinations(range(n), 2):
        if rng.random() < density:
            f ^= (x >> i) & (x >> j) & 1
    return f


def direct_checks():
    x10 = np.arange(1024)
    base10 = ((x10 % 8 == 0) ^ (x10 // 8 % 8 == 0)).astype(np.int64)
    x9 = np.arange(512)
    base9 = ((x9 % 8 == 0) ^ (x9 // 8 % 8 == 0)).astype(np.int64)
    delta9 = (x9 % 8 == 0).astype(np.int64)
    seen10, seen9, seend = set(), set(), set()
    for trial in range(6000):
        dens = (0.03, 0.08, 0.2, 0.5)[trial % 4]
        s = int((1 - 2 * (base10 ^ random_quadratic(10, rng, dens))).sum())
        assert s in T10, s
        seen10.add(s)
        s = int((1 - 2 * (base9 ^ random_quadratic(9, rng, dens))).sum())
        assert s in T9, s
        seen9.add(s)
        s = int((1 - 2 * (delta9 ^ random_quadratic(9, rng, dens))).sum())
        assert s in D9, s
        seend.add(s)
    return seen10, seen9, seend



# --------------------------------------------------------------- RM(3,6) by MacWilliams
def rm36_weights():
    wts = np.bitwise_count(quadratics(6)).astype(np.int64)
    A = np.bincount(wts, minlength=65)          # weight enumerator of RM(2,6)
    assert A.sum() == 1 << 22
    B = []
    for j in range(65):                          # dual code RM(3,6)
        tot = 0
        for i in range(65):
            if A[i]:
                kraw = sum((-1) ** s * comb(i, s) * comb(64 - i, j - s)
                           for s in range(max(0, j - 64 + i), min(i, j) + 1))
                tot += int(A[i]) * kraw
        assert tot % (1 << 22) == 0
        B.append(tot >> 22)
    assert sum(B) == 1 << 42
    return B



# Walsh magnitudes of two disjoint triples on nine and eight bits.
def triples_spectrum(n):
    x = np.arange(1 << n)
    f = ((x % 8 == 0) ^ (x // 8 % 8 == 0)).astype(np.int64)
    F = wh(1 - 2 * f)
    one = [a for a in range(1, 64) if (a % 8 == 0) != (a // 8 == 0)]
    return int(f.sum()), int(F[0]), sorted({int(abs(F[a])) for a in one}), f



# --------------------------------------------- six-bit analogue of the third cut (control)
def cubic_classes6():
    """Orbit representatives of GL(6,2) on cubic forms, by breadth-first search."""
    tri = list(combinations(range(6), 3))
    idx = {t: i for i, t in enumerate(tri)}
    gens = []
    for i, j in product(range(6), repeat=2):
        if i == j:
            continue
        cols = []
        for t in tri:                       # x_i -> x_i + x_j modulo lower degree
            v = 1 << idx[t]
            if i in t and j not in t:
                v |= 1 << idx[tuple(sorted((set(t) - {i}) | {j}))]
            cols.append(v)
        lo = np.zeros(1024, dtype=np.int64)
        hi = np.zeros(1024, dtype=np.int64)
        for a in range(1024):
            for b in range(10):
                if a >> b & 1:
                    lo[a] ^= cols[b]
                    hi[a] ^= cols[10 + b]
        gens.append((lo, hi))
    label = np.full(1 << 20, -1, dtype=np.int64)
    reps = []
    for f in range(1 << 20):
        if label[f] >= 0:
            continue
        reps.append(f)
        label[f] = len(reps) - 1
        front = np.array([f])
        while front.size:
            new = []
            for lo, hi in gens:
                g = lo[front & 1023] ^ hi[front >> 10]
                g = np.unique(g[label[g] < 0])
                if g.size:
                    label[g] = len(reps) - 1
                    new.append(g)
            front = np.concatenate(new) if new else np.array([], dtype=np.int64)
    assert np.bincount(label).sum() == 1 << 20
    return [[tri[i] for i in range(20) if r >> i & 1] for r in reps]


def analogue6():
    """Every word of degree at most three and weight 16 on six bits has a hyperplane section
    of weight at most four.  This is the six-bit form of the lemma on weight 128 in nine bits
    and is checked here over all affine classes, as a test of that argument."""
    reps = cubic_classes6()
    assert len(reps) == 6
    Q = quadratics(6)
    pw = np.uint64(1) << np.arange(64, dtype=np.uint64)
    total = 0
    for rep in reps:
        c = np.zeros(64, dtype=np.uint64)
        for i, j, k in rep:
            c ^= ((p6 >> i) & (p6 >> j) & (p6 >> k) & 1).astype(np.uint64)
        c = np.uint64((c * pw).sum())
        words = Q ^ c
        words = words[np.bitwise_count(words) == 16]
        if not words.size:
            continue
        tt = ((words[:, None] >> np.arange(64, dtype=np.uint64)) & np.uint64(1)).astype(np.int64)
        F = 1 - 2 * tt
        i = 1
        while i < 64:
            u = F.reshape(F.shape[0], -1, 2, i)
            a, b = u[:, :, 0].copy(), u[:, :, 1].copy()
            u[:, :, 0] = a + b
            u[:, :, 1] = a - b
            i *= 2
        assert np.all(F[:, 0] == 32)
        assert np.all(abs(F[:, 1:]).max(axis=1) >= 16)
        total += words.shape[0]
    return total




# --------------------------------------------- the comparisons on actual words (control)
def from_masks(masks, n=11):
    x = np.arange(1 << n)
    f = np.zeros(1 << n, dtype=np.int64)
    for m in masks:
        f ^= ((x & m) == m)
    return f


def sections(f):
    """Weights of f on both sides of every affine hyperplane, from the Walsh transform."""
    F = wh(1 - 2 * f)
    return (int(f.sum()) - abs(F[1:]) // 2) // 2, F


def real_words():
    # two boundary representatives at 640 from high640_checks.txt, and the two words at 592
    words = {
        "640 model 0": from_masks([0, 1, 2, 3, 4, 5, 6, 7, 32, 33, 34, 36, 41, 50, 81, 100, 112]),
        "640 model 4": from_masks([0, 1, 2, 3, 4, 5, 6, 7, 128, 129, 130, 132, 137, 146, 256, 257,
                                   258, 260, 289, 322, 384, 385, 386, 388]),
    }
    x = np.arange(2048)
    z, u, a, b, c, d, e, f, g, h = [(x >> j) & 1 for j in range(10)]
    words["592 factor"] = z * a * b ^ u * (c * d ^ e * f ^ g * h)
    words["592 triples"] = ((x % 8 == 0) * 1) ^ ((x // 8 % 8 == 0) * 1) ^ (e * f * g)
    for name, T in words.items():
        w = int(T.sum())
        low, F = sections(T)
        m = int(low.min())
        assert abs(F[1:]).max() == 2 * w - 4 * m
        assert not fails(2048, w, 2 * w - 4 * m) or m < 256
        assert variance_holds(T)
        # a lightest section and its own lightest section
        a0 = 1 + int(np.argmax(abs(F[1:])))
        side = (np.bitwise_count(x & a0) & 1) == (0 if F[a0] > 0 else 1)
        U = T[side]
        assert U.sum() == m and variance_holds(U)
        lowU, FU = sections(U)
        r = int(lowU.min())
        assert abs(FU[1:]).max() <= 2 * w - 4 * m
        assert m < 256 or not fails(1024, m, 2 * m - 4 * r)
        print("control", name, "weight", w, "m", m, "r", r)
        assert (w, m) in ((640, 256), (592, 128), (592, 224))
        assert m != 256 or r == 64


def controls():
    print("six-bit coset of two disjoint triples: sign sums", sorted(S6[0]))
    seen10, seen9, seend = direct_checks()
    print("direct sums observed:", len(seen10), len(seen9), len(seend), "values, all predicted")
    B36 = rm36_weights()
    low = [j for j in range(1, 16) if B36[j]]
    assert low == [8, 12, 14], low
    print("RM(3,6) weights below 16:", low, "with counts", [B36[j] for j in low])
    wt9, s9, one9, f9 = triples_spectrum(9)
    wt8, s8, one8, f8 = triples_spectrum(8)
    assert (wt9, s9, one9) == (112, 288, [96]) and (wt8, s8, one8) == (56, 144, [48])
    assert variance_holds(f9) and variance_holds(f8)      # sanity of the inequality itself
    print("six-bit analogue of the third cut holds on", analogue6(), "words of weight 16")
    real_words()


# --------------------------------------------------------------- the argument
KT10 = {128: "A", 192: "A", 224: "AB", 240: "A"}    # Kasami-Tokura, RM(3,10), below 256
KT9 = {64: "A", 96: "A", 112: "AB", 120: "A"}       # RM(3,9), below 128
KT8 = {32: "A", 48: "A", 56: "AB"}                  # RM(3,8), below 64


def below_256(w, log):
    """Types with minimum section below 256 that survive."""
    out = []
    # Affine factor: zero nine-flat, three quadratic nine-bit sections, each of weight >= m.
    if w % 16 == 0:
        out += [("factor", m) for m in KT10 if 3 * m <= w]
    else:
        log.append("affine factor: 16 does not divide %d" % w)
    # Disjoint triples: the parallel section has sign sum 1024-2(w-224).
    s = 1024 - 2 * (w - 224)
    if s in T10 and s != 0:
        out.append(("triples", 224, sorted(T10[s])))
    else:
        log.append("disjoint triples: sign sum %d is not attained" % s)
    return out


def third_cut(r, P, log, tag):
    """Nine-bit word of weight r >= 128 with nonconstant magnitudes at most P."""
    out = []
    for r2 in range(0, r // 2 + 1, 4):
        if 2 * r - 4 * r2 > P:
            continue                      # restricted peak
        if 2 * r2 == r:
            continue                      # all nonconstant coefficients zero, impossible
        if r2 >= 64:
            # no structure theory used here: leave as a survivor unless Parseval fails
            peak = 2 * r - 4 * r2
            if 511 * peak * peak < 512 * 512 - (512 - 2 * r) ** 2:
                continue
            out.append((r2, "?"))
            continue
        if r2 not in KT8:
            continue
        if "A" in KT8[r2] and 3 * r2 <= r:
            out.append((r2, "A"))
        if "B" in KT8[r2] and 48 <= 2 * r - 4 * r2:
            out.append((r2, "B"))
    log.append("%s third cut r=%d P=%d: %s" % (tag, r, P, out if out else "empty"))
    return out


def triples_second(w, m, P, log):
    """Second cut of type B: nine-bit sections delta+delta and delta+delta+R' inside U."""
    p = 2 * w - 4 * m
    s = 512 - 2 * (m - 112)
    opts = sorted(T9.get(s, ()))
    kept = []
    for k, l, v in opts:
        if k == 0 and l >= 1 and s > P:
            continue                      # a coupling repeats the magnitude s away from zero
        kept.append((k, l, v))
    if not kept:
        log.append("m=%d triples: second sum %d impossible, options %s" % (m, s, opts))
        return False
    if kept != [(0, 0, s // 8)]:
        log.append("m=%d triples: unresolved options %s" % (m, kept))
        return True
    # U ignores the three extra bits.  Its six-bit second word has sign sum s/8.
    assert (s // 8) % 4 == 0
    if 2 * m - 448 == 96:
        # fourteen magnitudes 96 force zero second coefficients: all eight row sums equal s/64
        assert s % 64 == 0 and (s // 64) % 2 == 1
        log.append("m=%d triples: row sums %d are odd" % (m, s // 64))
        return False
    s2 = 1024 - 2 * (w - m)
    if s2 > p:
        # the other ten-bit section ignores the three extra bits as well
        if (w - m) % 32 != 0:
            log.append("m=%d triples: other section weight %d is not 8 times a multiple of four"
                       % (m, w - m))
            return False
    log.append("m=%d triples: unresolved after U ignores three bits" % m)
    return True


def boundary_type(w, m, log):
    """m>=256 with a six-flat of weight 64 on a nine-flat.  The other three nine-flats carry
    delta(x)+quadratic, weigh at least m-64, are multiples of eight and sum to w-64."""
    ok = []
    lo = m - 64
    for a in range(lo, w, 8):
        for b in range(a, w, 8):
            c = w - 64 - a - b
            if c < b:
                break
            if c % 8:
                continue
            if all(512 - 2 * t in D9 and 512 - 2 * t != 0 or t == 256 for t in (a, b, c)):
                ok.append((a, b, c))
    if not ok:
        bad = sorted({t for a in range(lo, w, 8) for b in range(a, w, 8)
                      for t in (a, b, w - 64 - a - b) if w - 64 - a - b >= b and 512 - 2 * t not in D9})
        log.append("m=%d r=64: no weight triple, unattained weights %s" % (m, bad))
    return ok


def survivors(w):
    log = []
    out = below_256(w, log)
    first = [m for m in range(256, w // 2 + 1, 8) if not fails(2048, w, 2 * w - 4 * m)]
    log.append("first variance comparison allows m in %s" % first)
    for m in first:
        p = 2 * w - 4 * m
        for r in range(0, m // 2 + 1, 4):
            if 2 * m - 4 * r > p:
                continue                  # restricted peak
            P = min(p, 2 * m - 4 * r)
            if fails(1024, m, P):
                continue                  # second variance comparison
            if r >= 128:
                if third_cut(r, P, log, "m=%d" % m):
                    out.append(("third", m, r))
                continue
            if r not in KT9:
                continue
            if "A" in KT9[r]:
                if 3 * r <= m:
                    if r == 64:
                        t = boundary_type(w, m, log)
                        if t:
                            out.append(("boundary", m, r, t))
                    else:
                        out.append(("factor9", m, r))
                else:
                    log.append("m=%d r=%d factor: 3r exceeds m" % (m, r))
            if "B" in KT9[r]:
                if P < 96:
                    log.append("m=%d r=112 triples: peak %d is below 96" % (m, P))
                elif triples_second(w, m, P, log):
                    out.append(("triples9", m, r))
    return out, log


if __name__ == "__main__":
    if W == 648:
        controls()
    out, log = survivors(W)
    for line in log:
        print(line)
    print("weight", W, "survivors", out)
    if W == 648:
        assert out == []
        # the individual facts quoted in the note
        assert 176 not in T10 and 112 not in D9 and 128 in D9
        assert [m for m in range(256, 325, 8) if not fails(2048, 648, 1296 - 4 * m)] == [256, 264, 272, 280, 288, 296]
        assert not fails(1024, 296, 80) and fails(1024, 296, 64)
        assert all(fails(1024, m, 2 * m - 512) for m in (256, 264, 272, 280, 288))
        # controls: the same procedure must not exclude weights where words are known
        ctl = {}
        for w in (592, 608, 624, 640, 656, 600, 616, 632):
            ctl[w] = survivors(w)[0]
        assert all(ctl[w] for w in (592, 608, 624, 640, 656))
        assert all(not ctl[w] for w in (600, 616, 632))
        assert ("boundary", 256, 64, [(192, 192, 192)]) in ctl[640]
        print("controls: survivors remain at 592, 608, 624, 640, 656 and none at 600, 616, 632")
        print("No cubic of weight 648 on eleven bits is nonconstant on every affine hyperplane")
