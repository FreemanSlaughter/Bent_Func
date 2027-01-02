"""Exact verifier for top11_c51.json (see top11_c51.md).

Cell (i,j)=(5,1) at t=992 and t=1056, where e=0.  The local states, the rows and the weight floors are those of
r10lp.md, imported from check_r10pairs.py and r10lp_check.py.  In a weight node with wt(q+M)=256 the ten-space
splits into four cosets of the eight-space V=rad(P+Q), the fibres.  One fibre is special (its levels have 112 and 144
points), three are balanced (levels of 128 points).  On three fibres q=M, on the fourth, E={q+M=1}, q=M+1.  New rows:

  'fib'  (h,bq,bm,cc,sq,sm,val): the word of type h (as in r10lp_check.row, h in 1,2,5,6) plus bq q+bm m+cc has
         weight at least val on the X cell (q,m)=(sq,sm).  val sums the section floors of the fibre levels in the
         cell, 8 on a level of a balanced fibre and 4 on a level of the special fibre (S1 of top11_c51.md).
  'Ulev' (v): u has weight at least v on the X level m=0.  Level gap of fixedrad_end.md for the pair (M,u).
  'act'  (lam): the sum over the X cell (q,m)=(1,1) of (-1)^u (x-y)/2 is at most lam/2.  Class 232 leaf only.

Each node with k0=256 is split by h=wt(u on M=0).  The checker asserts that the leaves of the split cover every
admissible h: the record weights up to the level limit of fixedrad_end.md, and the first non-record weight.  A leaf
'Ulev' v covers every h>=v.  The leaf 'act' covers the class-232 weight 66 if lam is at least the largest absolute
sum L1N over all class-232 records, isotropic planes and cosets.

With --l1 L1 --l1n L1N (as verify_top11_c51.sh runs it), L1 being the output of top11_gap_l1.cpp and L1N that of
top11_c51_l1n.cpp on the rerun enumeration, the record weights and L1N are read from these files and compared with
the constants below.  The class-232 distribution of L1N is also recomputed here from the model 1+s3+s4 with q=s2 of
top11_gap.md, by orbits of isotropic planes, and compared with the file.  Without the files the constants are not
tied, and the checker says so.

Run python3 check_top11_c51.py [--l1 L1 --l1n L1N] from the degree11 directory.  Standard library only (plus the
archive files).
"""
import json
import random
import re
import sys
import time
from ast import literal_eval
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, factorial
from pathlib import Path

sys.dont_write_bytecode = True
import check_r10pairs as old   # noqa: E402
import r10lp_check as new      # noqa: E402
import check_top11_gap as g50  # noqa: E402  (objective, pins of the local states, level limits, record lines)
import check_top11_gap41 as g41  # noqa: E402  (the fibre word and the control helpers)

HERE = Path(__file__).parent
OLD_KINDS = {'o', 'P', 'n', 'q', 'm', 'k', 'w', 'F', 'O'}
TARGET = {992: 792, 1056: 836}
RECORD_H = {496: (66, 86), 528: (82,)}   # record level weights of the enumeration, by n'=wt T' (top11_gap_l1.cpp)
H232 = 66                                # level weight of the class-232 records
L1N232 = 11808                           # largest L1N over the class-232 records (top11_c51_l1n.cpp)
SECTION = {'special': 4, 'balanced': 8}  # S1: least weight of a section on one level of a fibre
N_PLANES = 86955                         # isotropic 2-spaces of a symplectic ten-space


# ---------------------------------------------------------------------------------------------------------
# Fibre structure of a weight node with k0=256, from explicit models

def parity(v):
    return bin(v).count('1') & 1


def models():
    """The normal forms of top11_c51.md: x=(w,alpha,gamma) with w in bits 0-5, alpha in bits 6,7, gamma in 8,9,
    q=s(w)+alpha.gamma+c0 and M=q+(gamma1+c1)(gamma2+c2).  For each (c0,c1,c2): wt q, wt M, and for each X cell
    (q,m) the list of (fibre kind, points) of its nonempty fibre levels."""
    out = []
    for c0, c1, c2 in product((0, 1), repeat=3):
        q = [0] * 1024
        M = [0] * 1024
        for x in range(1024):
            w, a1, a2, g1, g2 = x & 63, x >> 6 & 1, x >> 7 & 1, x >> 8 & 1, x >> 9 & 1
            s = (w & 1) * (w >> 1 & 1) ^ (w >> 2 & 1) * (w >> 3 & 1) ^ (w >> 4 & 1) * (w >> 5 & 1)
            q[x] = s ^ (a1 & g1) ^ (a2 & g2) ^ c0
            M[x] = q[x] ^ ((g1 ^ c1) & (g2 ^ c2))
        # polar of q+M has rank 2 and q+M has weight 256; its radical is gamma=0, so the fibres are gamma=const
        assert sum(a ^ b for a, b in zip(q, M)) == 256
        cells = {}
        for sq, sm in product((0, 1), repeat=2):
            lev = []
            for gam in range(4):
                pts = [x for x in range(1024) if x >> 8 == gam and q[x] == sq and M[x] == sm]
                if not pts:
                    continue
                # special fibre: q does not depend on alpha; balanced fibre: it does, on every w
                kind = 'special' if gam == 0 else 'balanced'
                if kind == 'special':
                    assert all(q[x] == q[x ^ 64] == q[x ^ 128] for x in pts)
                    assert len(pts) in (112, 144)
                else:
                    assert len(pts) == 128
                    assert all(sum(q[(x & ~0xC0) | (al << 6)] == sq for al in range(4)) == 2 for x in pts)
                lev.append((kind, len(pts)))
            cells[sq, sm] = lev
        out.append(((c0, c1, c2), sum(q), sum(M), cells))
    return out


def cell_floors(t, m0, section=None):
    """The floors of the four X cells at the node (t, m0) with k0=256, the same for every matching model."""
    section = SECTION if section is None else section
    found = set()
    for c, wq, wm, cells in models():
        if wq == t // 2 and wm == m0:
            found.add(tuple(sorted((k, sum(section[kind] for kind, _ in lev)) for k, lev in cells.items())))
    assert len(found) == 1, ('fibre pattern not unique or missing', t, m0, found)
    return dict(found.pop())


# ---------------------------------------------------------------------------------------------------------
# Rows and leaves

def coef(tag, st, ctx, floors, allowed, variant=None):
    """allowed maps each new row kind permitted in the leaf to its required value (None for 'fib').  variant is
    used by negative controls only."""
    k = tag[0]
    if k in OLD_KINDS:
        return new.row(tag, st, ctx)
    assert k in allowed, ('row not allowed in this leaf', tag)
    assert k == 'fib' or tag[1] == allowed[k], ('row value differs from the leaf', tag, allowed[k])
    phase, q, x, y, f, g, m, u = st
    if k == 'fib':
        _, h, bq, bm, cc, sq, sm, val = tag
        assert h in (1, 2, 5, 6) and (bq, bm, cc) in set(product((0, 1), repeat=3)), tag
        assert val == floors[sq, sm], ('fibre floor differs from the derived one', tag, floors[sq, sm])
        return -int(phase == 0 and q == sq and m == sm) * g41.word(h, bq, bm, cc, st), -val
    if k == 'Ulev':
        return -int(phase == 0 and m == 0) * u, -tag[1]
    if k == 'act':
        assert (x - y) % 2 == 0
        sq = 0 if variant == 'cell01' else 1
        sign = -1 if variant == 'neg' else 1
        return sign * int(phase == 0 and q == sq and m == 1) * (1 - 2 * u) * (x - y) // 2, tag[1] // 2
    raise AssertionError(('unknown row', tag))


def check_leaf(states, ctx, leaf, floors, allowed, variant=None):
    scale = leaf['scale']
    assert type(scale) is int and scale >= 0
    terms = [(literal_eval(t), v) for t, v in leaf['mult'].items()]
    assert all(type(v) is int and v > 0 for _, v in terms)
    limit = None
    for st in states:
        a = b = 0
        for tag, mult in terms:
            v, w = coef(tag, st, ctx, floors, allowed, variant)
            a += mult * v
            b += mult * w
        assert a >= scale * g50.objective(st), ('pointwise check failed', st)
        if limit is None:
            limit = b
        assert limit == b, 'right side depends on the state'
    if scale == 0:
        assert limit < 0, 'Farkas certificate does not give a contradiction'
        return None
    return Fraction(limit, scale)


def admissible(m0, record_h):
    """Admissible level weights h=wt(u on M=0) at wt M=m0: the record weights up to the level limit, and the first
    non-record weight (standing for all larger ones).  The level weight is 2 modulo four (genzero.md)."""
    limit = g50.LEVEL_LIMIT[1024 - m0]
    inside = [h for h in record_h[m0] if h <= limit]
    assert inside and all(h % 4 == 2 for h in inside)
    return inside + [limit + 4]


def check_split(t, m0, node, record_h, l1n):
    """Checks that the leaves of a split node cover every admissible h.  Returns the fibre floors."""
    floors = cell_floors(t, m0)
    kinds = [tuple(n['kind']) for n in node]
    for h in admissible(m0, record_h):
        covered = False
        for kind in kinds:
            if kind[0] == 'Ulev' and kind[1] <= h:
                covered = True
            elif kind[0] == 'act' and m0 == 496 and h == H232 and kind[1] >= l1n:
                covered = True
        assert covered, ('level weight not covered', t, m0, h, kinds)
    return floors


def cell_guard(key):
    t, i, j = map(int, key.split(','))
    assert (i, j) == (5, 1) and t in (992, 1056), 'the split is proved only for the cell (5,1) with e=0'
    return t, i, j


def check_cell(key, cert, record_h=None, l1n=None, states=None, variant=None, section=None):
    record_h = RECORD_H if record_h is None else record_h
    l1n = L1N232 if l1n is None else l1n
    t, i, j = cell_guard(key)
    bounds = new.floors()[i, j]
    states = list(old.states(0)) if states is None else states
    assert len(states) == 343, ('the local states of e=0 are 343', len(states))
    vals = []
    for leaf in cert['leaves']:
        fix = leaf['fix']
        assert set(fix) <= set(new.KEYS)
        ctx = (t // 2, i, j, bounds, fix)
        if 'plain' in leaf:
            assert set(leaf) == {'fix', 'plain'}
            vals.append(check_leaf(states, ctx, leaf['plain'], {}, {}))
            continue
        assert set(leaf) == {'fix', 'split'}
        assert fix.get('k0') == 256 and 'm0' in fix, ('split only at a node with wt(q+M)=256', fix)
        floors = check_split(t, fix['m0'], leaf['split'], record_h, l1n)
        if section is not None:
            floors = cell_floors(t, fix['m0'], section)
        for n in leaf['split']:
            allowed = {'fib': None, n['kind'][0]: n['kind'][1]}
            vals.append(check_leaf(states, ctx, n['cert'], floors, allowed, variant))
    for full in product(new.allowed(i), new.allowed(j), new.allowed(i), new.allowed(j)):
        d = dict(zip(new.KEYS, full))
        assert any(all(d[k] == v for k, v in leaf['fix'].items()) for leaf in cert['leaves']), ('uncovered', d)
    live = [v for v in vals if v is not None]
    bound = 4 * (max(live) // 4)
    assert bound <= cert['target'], ('the leaves do not prove the stated bound', bound, cert['target'])
    return max(live), bound, len(vals)


def check_entry(key, entry, **kw):
    """check_cell and the equality of the proved bound with the entry's target and with TARGET."""
    best, bound, n = check_cell(key, entry, **kw)
    t = int(key.split(',')[0])
    assert bound == entry['target'] == TARGET[t], ('bound, stated target, and TARGET differ', bound, entry['target'])
    return best, bound, n


def check_file(cert):
    """The certificate file must hold exactly the two cells of the note, with the stated bounds."""
    assert set(cert) == {f'{t},5,1' for t in TARGET}, ('certificate entries', sorted(cert))
    for t, b in TARGET.items():
        assert cert[f'{t},5,1']['target'] == b, ('claimed bound', t, cert[f'{t},5,1']['target'])


def pin_rows(states):
    """'Ulev' and 'act' against formulas in the raw integers of each state (g50.raw_bits)."""
    count = 0
    for st in states:
        phase, q, x, y = st[:4]
        f, g, m, u = g50.raw_bits(st)
        v, r = coef(('Ulev', 82), st, None, {}, {'Ulev': 82})
        assert (v, r) == (-int(phase == 0 and m == 0) * u, -82)
        v, r = coef(('act', L1N232), st, None, {}, {'act': L1N232})
        exp = (1 - 2 * u) * (x - y) // 2 if phase == 0 and q == 1 and m == 1 else 0
        assert (v, r) == (exp, L1N232 // 2)
        count += 1
    return count


# ---------------------------------------------------------------------------------------------------------
# The record constants, tied to the enumeration

N_LINE = re.compile(r"^nE (\d+) a (\d+) L1E (\d+) L1N (\d+) count (\d+)$")
R_LINE = re.compile(r"^records of class 232: (\d+) of (\d+)$")
M_LINE = re.compile(r"^largest L1N nE (\d+) (\d+)$")


def read_l1n(path):
    dist, largest, rec = {}, {}, None
    for line in Path(path).read_text().splitlines():
        if (mt := N_LINE.match(line)):
            ne, a, le, ln, c = map(int, mt.groups())
            assert (ne, a, le, ln) not in dist and c > 0
            dist[ne, a, le, ln] = c
        elif (mt := M_LINE.match(line)):
            largest[int(mt.group(1))] = int(mt.group(2))
        elif (mt := R_LINE.match(line)):
            rec = (int(mt.group(1)), int(mt.group(2)))
    assert dist and largest and rec, ('incomplete file', path)
    return dist, largest, rec


def tie_constants(l1_path, l1n_path, l1n_const=None):
    """RECORD_H and H232 from the record lines of top11_gap_l1.cpp, L1N232 from top11_c51_l1n.cpp."""
    l1n_const = L1N232 if l1n_const is None else l1n_const
    recs = g50.read_l1(l1_path)
    hs = {}
    for (n, h) in recs:
        hs.setdefault(n, []).append(h)
    assert {n: tuple(sorted(v)) for n, v in hs.items()} == RECORD_H, ('record weights', hs)
    dist, largest, (n232, nall) = read_l1n(l1n_path)
    assert recs[496, H232][0] == n232 == 264, ('class-232 records', recs[496, H232], n232)
    assert nall == sum(c for c, _, _ in recs.values()), ('all records', nall)
    assert sum(dist.values()) == n232 * N_PLANES * 4, 'every record, plane and coset counted once'
    for ne in largest:
        assert largest[ne] == max(ln for (n, a, le, ln) in dist if n == ne)
    assert max(largest.values()) == l1n_const, ('largest L1N differs from the constant', largest, l1n_const)
    return dist, largest


# ---------------------------------------------------------------------------------------------------------
# Independent recomputation: the class-232 model 1+s3+s4 with q=s2, by orbits of isotropic planes

def model_distribution():
    """Distribution of (nE, a, L1E, L1N) over the isotropic planes of the polar of s2 and their cosets, for the
    model of top11_gap.md.  Planes are taken up to permutations of the ten coordinates.  An ordered pair (a1,a2)
    of distinct nonzero vectors is determined up to permutation by (|a1-a2|, |a2-a1|, |a1&a2|); each plane has
    six ordered pairs."""
    wt = [bin(v).count('1') for v in range(1024)]
    s2 = [comb(k, 2) % 2 for k in wt]
    B0 = [(1 + comb(k, 3) + comb(k, 4)) % 2 for k in wt]
    W = g50.fwt([s * (1 - 2 * b) for b, s in zip(B0, s2)])
    HT = g50.fwt([(1 - s) * b for b, s in zip(B0, s2)])
    TT = g50.fwt(s2)
    assert sum(abs(w) for w in W) == 11296 and sum(B0[x] for x in range(1024) if not s2[x]) == H232
    full = 1023

    def pvec(v):   # the polar of s2: P(v,x) = pvec(v).x
        return (full if wt[v] & 1 else 0) ^ v

    dist = Counter()
    ordered = 0
    for i, j, k in product(range(11), repeat=3):
        if i + j + k > 10:
            continue
        a1 = (1 << (i + k)) - 1
        a2 = ((1 << (k + j)) - 1) << i
        if a1 == 0 or a2 == 0 or a1 == a2 or parity(pvec(a1) & a2):
            continue
        mult = factorial(10) // (factorial(i) * factorial(j) * factorial(k) * factorial(10 - i - j - k))
        ordered += mult
        p1, p2 = pvec(a1), pvec(a2)
        ps = (0, p1, p2, p1 ^ p2)
        seen = set()
        data = {e: [0, 0, 0, 0] for e in range(4)}
        for om in range(1024):
            if om in seen:
                continue
            coset = [om ^ p for p in ps]
            seen.update(coset)
            wv = [W[c] for c in coset]
            for e in range(4):
                hw = sum((-1) ** parity(sv & e) * wv[sv] for sv in range(4))
                assert hw % 4 == 0
                data[e][2] += abs(hw)
                data[e][3] += sum(abs(wv[l] - (-1) ** parity(l & e) * hw // 4) for l in range(4))
        for e in range(4):
            tt = sum((-1) ** parity(sv & e) * TT[ps[sv]] for sv in range(4))
            hh = sum((-1) ** parity(sv & e) * HT[ps[sv]] for sv in range(4))
            assert tt % 4 == 0 and hh % 4 == 0
            dist[tt // 4, hh // 4, data[e][2], data[e][3]] += mult
    assert ordered == 6 * N_PLANES, ordered
    return {k: Fraction(v, 6) for k, v in dist.items()}


# ---------------------------------------------------------------------------------------------------------
# The six-bit facts behind S1, and a test of the fibre structure on random words

def anf(tt):
    a = list(tt)
    n = len(a).bit_length() - 1
    for i in range(n):
        for x in range(len(a)):
            if x >> i & 1:
                a[x] ^= a[x ^ (1 << i)]
    return a


def degree(tt):
    return max((bin(x).count('1') for x, c in enumerate(anf(tt)) if c), default=-1)


def six_bit_facts():
    """(1) Gamma_2(s) has odd weight on both levels of s=w0w1+w2w3+w4w5, and every monomial of degree at most three
    has even weight there.  (2) Every nonzero six-bit word of weight at most three has degree at least five, so a
    nonzero word of degree at most four has weight at least four."""
    s = [(w & 1) * (w >> 1 & 1) ^ (w >> 2 & 1) * (w >> 3 & 1) ^ (w >> 4 & 1) * (w >> 5 & 1) for w in range(64)]
    pairs = [(w & 1) * (w >> 1 & 1) for w in range(64)], [(w >> 2 & 1) * (w >> 3 & 1) for w in range(64)], \
        [(w >> 4 & 1) * (w >> 5 & 1) for w in range(64)]
    g2 = [(a * b + a * c + b * c) % 2 for a, b, c in zip(*pairs)]
    assert degree(g2) == 4 and sum(s) == 28
    out = {}
    for c in (0, 1):
        lev = [w for w in range(64) if s[w] == c]
        out[c] = (len(lev), sum(g2[w] for w in lev))
        assert out[c][1] % 2 == 1, 'Gamma_2 has even weight on a level'
        for mono in range(64):
            if bin(mono).count('1') <= 3:
                assert sum(1 for w in lev if w & mono == mono) % 2 == 0
    low = 0
    for k in (1, 2, 3):
        for pts in __import__('itertools').combinations(range(64), k):
            tt = [0] * 64
            for p in pts:
                tt[p] = 1
            assert degree(tt) >= 5, pts
            low += 1
    return out, low


def random_fibre_test(trials=30, seed=1):
    """Random actual words on ten bits.  Take a random affine image of a model (q, M), and words f, u with fourth
    parts Gamma(Q) and Gamma(P) plus random cubic words.  On each fibre (coset of rad(P+Q)) the restrictions of
    f, u, f+qM, u+qM have degree at most four, with the same fourth part (f+u restricts to degree three), qM
    restricts to degree two, the derivatives along U=rad(Q restricted to V) have degree two, the second derivative
    degree one, and every cell weight is at least its floor."""
    rng = random.Random(seed)
    checked = 0
    for trial in range(trials):
        c0, c1, c2 = rng.randrange(2), rng.randrange(2), rng.randrange(2)
        # random invertible linear map A and translation b: x -> A x + b, as images of the unit vectors
        while True:
            cols = [rng.randrange(1, 1024) for _ in range(10)]
            basis, ok = [], True
            for v in cols:
                for bv in basis:
                    v = min(v, v ^ bv)
                if v == 0:
                    ok = False
                    break
                basis.append(v)
            if ok:
                break
        b = rng.randrange(1024)

        def lin(x):
            r = b
            for k in range(10):
                if x >> k & 1:
                    r ^= cols[k]
            return r
        img = [lin(x) for x in range(1024)]
        inv = [0] * 1024
        for x, yv in enumerate(img):
            inv[yv] = x

        def model(z):   # model coordinates z=(w,alpha,gamma)
            w, a1, a2, g1, g2 = z & 63, z >> 6 & 1, z >> 7 & 1, z >> 8 & 1, z >> 9 & 1
            sw = (w & 1) * (w >> 1 & 1) ^ (w >> 2 & 1) * (w >> 3 & 1) ^ (w >> 4 & 1) * (w >> 5 & 1)
            qq = sw ^ (a1 & g1) ^ (a2 & g2) ^ c0
            mm = qq ^ ((g1 ^ c1) & (g2 ^ c2))
            # Gamma of the monomial lists: q has monomials w0w1,w2w3,w4w5,a1g1,a2g2; M adds g1g2 (and lower terms)
            mq = [(w & 1) * (w >> 1 & 1), (w >> 2 & 1) * (w >> 3 & 1), (w >> 4 & 1) * (w >> 5 & 1), a1 & g1, a2 & g2]
            gq = comb(sum(mq), 2) % 2
            gp = comb(sum(mq) + (g1 & g2), 2) % 2
            return qq, mm, gq, gp
        # words on the actual ten-space: compose with the inverse map
        q = [0] * 1024
        M = [0] * 1024
        GQ = [0] * 1024
        GP = [0] * 1024
        for x in range(1024):
            q[x], M[x], GQ[x], GP[x] = model(inv[x])

        def rand_cubic():
            coef = [0] * 1024
            for mono in range(1024):
                if bin(mono).count('1') <= 3 and rng.random() < 0.5:
                    coef[mono] = 1
            return anf(coef)      # the ANF transform is an involution
        f = [a ^ c for a, c in zip(GQ, rand_cubic())]
        u = [a ^ c for a, c in zip(GP, rand_cubic())]
        qm = [a & c for a, c in zip(q, M)]
        assert degree(f) == 4 and degree(u) == 4 and degree(q) == 2 and degree(M) == 2
        assert sum(a ^ c for a, c in zip(q, M)) == 256
        # fibres: cosets of the image of gamma=0, i.e. of span(A e_0..A e_7)
        vbasis = cols[:8]
        ubasis = cols[6:8]
        reps = sorted({min(lin(z) for z in range(g << 8, (g << 8) + 256)) for g in range(4)})
        words = {'f': f, 'u': u, 'f+qm': [a ^ c for a, c in zip(f, qm)], 'u+qm': [a ^ c for a, c in zip(u, qm)]}
        for gam in range(4):
            base = lin(gam << 8)

            def point(z):     # z in F_2^8: base + sum z_k A e_k
                r = base
                for k in range(8):
                    if z >> k & 1:
                        r ^= cols[k]
                return r
            pts = [point(z) for z in range(256)]
            res = {k: [wd[p] for p in pts] for k, wd in words.items()}
            assert degree([a ^ c for a, c in zip(res['f'], res['u'])]) <= 3
            assert degree([qm[p] for p in pts]) <= 2
            for k, r in res.items():
                assert degree(r) <= 4
                d1 = [r[z] ^ r[z ^ 64] for z in range(256)]
                d2 = [r[z] ^ r[z ^ 128] for z in range(256)]
                d12 = [r[z] ^ r[z ^ 64] ^ r[z ^ 128] ^ r[z ^ 192] for z in range(256)]
                assert degree(d1) <= 2 and degree(d2) <= 2 and degree(d12) <= 1, (k, gam)
        # cell floors on the actual words, all affine corrections
        t = 2 * sum(q)
        m0 = sum(M)
        fl = cell_floors(t, m0)
        for (sq, sm), val in fl.items():
            cell = [x for x in range(1024) if q[x] == sq and M[x] == sm]
            for wd in words.values():
                for c in (0, 1):
                    assert sum(wd[x] ^ c for x in cell) >= val
        checked += 1
    return checked


# ---------------------------------------------------------------------------------------------------------
# Negative controls

def controls(cert, tied):
    print('negative controls (each must be rejected):')
    key = '1056,5,1'
    c = cert[key]

    def node(bad, m0):
        return next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == m0)['split']

    def no_active():
        bad = json.loads(json.dumps(c))
        n = next(n for n in node(bad, 496) if n['kind'][0] == 'act')
        g41.setup(any(t.startswith("('act'") for t in n['cert']['mult']), 'no active row in the class-232 leaf')
        n['cert']['mult'] = {t: v for t, v in n['cert']['mult'].items() if not t.startswith("('act'")}
        check_cell(key, bad)
    g41.expect_failure('class-232 leaf without the active row', no_active)

    def small_l1n():
        bad = json.loads(json.dumps(c))
        n = next(n for n in node(bad, 496) if n['kind'][0] == 'act')
        n['kind'] = ['act', 11744]
        n['cert']['mult'] = {t.replace("('act', 11808)", "('act', 11744)"): v for t, v in n['cert']['mult'].items()}
        check_cell(key, bad)
    g41.expect_failure('class-232 leaf with L1N=11744, the largest value on balanced E only', small_l1n)

    def ulev90():
        bad = json.loads(json.dumps(c))
        n = next(n for n in node(bad, 496) if n['kind'][0] == 'Ulev')
        n['kind'] = ['Ulev', 90]
        n['cert']['mult'] = {t.replace("('Ulev', 86)", "('Ulev', 90)"): v for t, v in n['cert']['mult'].items()}
        check_cell(key, bad)
    g41.expect_failure('node wt M=496 with the leaf h>=90, leaving the records of weight 86 uncovered', ulev90)

    def ulev86():
        bad = json.loads(json.dumps(c))
        n = node(bad, 528)[0]
        n['kind'] = ['Ulev', 86]
        n['cert']['mult'] = {t.replace("('Ulev', 82)", "('Ulev', 86)"): v for t, v in n['cert']['mult'].items()}
        check_cell(key, bad)
    g41.expect_failure('node wt M=528 with the leaf h>=86, leaving the records of weight 82 uncovered', ulev86)

    def act_at_528():
        bad = json.loads(json.dumps(c))
        nd = node(bad, 496)
        node(bad, 528)[:] = [next(n for n in nd if n['kind'][0] == 'act')]
        check_cell(key, bad)
    g41.expect_failure('class-232 leaf alone at wt M=528, where the class does not occur', act_at_528)

    def fake_record():
        check_cell(key, c, record_h={496: (66, 70, 86), 528: (82,)})
    g41.expect_failure('a hypothetical record of level weight 70 on 528 points', fake_record)

    def other_section():
        check_cell(key, c, section={'special': 4, 'balanced': 10})
    g41.expect_failure('section floor 10 on a level of a balanced fibre', other_section)

    def spec8():
        check_cell('992,5,1', cert['992,5,1'], section={'special': 8, 'balanced': 8})
    g41.expect_failure('section floor 8 on a level of the special fibre', spec8)

    def swapped_pattern():
        bad = json.loads(json.dumps(c))
        a = next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == 496)
        b = next(l for l in bad['leaves'] if 'split' in l and l['fix']['m0'] == 528)
        a['fix']['m0'], b['fix']['m0'] = 528, 496
        check_cell(key, bad)
    g41.expect_failure('splits of the nodes wt M=496 and 528 exchanged', swapped_pattern)

    def fib_h3():
        st = next(s for s in old.states(0) if s[0] == 0 and s[1] == 0 and s[6] == 0)
        coef(('fib', 3, 0, 0, 0, 0, 0, 24), st, None, {(0, 0): 24}, {'fib': None})
    g41.expect_failure('fibre row for the word f+u (h=3), whose fourth part vanishes on the fibres', fib_h3)

    def act_cell01():
        check_cell(key, c, variant='cell01')
    g41.expect_failure('active row on the cell (0,1) instead of (1,1)', act_cell01)

    def act_neg():
        check_cell(key, c, variant='neg')
    g41.expect_failure('active row with the sign of O reversed (valid in either sign, so this only shows that '
                       'the certificate depends on the sign)', act_neg)

    def lowered_multiplier():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if 'plain' in l and l['plain']['scale'] > 0)['plain']
        tag, v = max(leaf['mult'].items(), key=lambda kv: kv[1])
        leaf['mult'][tag] = v - 1
        check_cell(key, bad)
    g41.expect_failure('one multiplier of a plain leaf lowered by one', lowered_multiplier)

    def few_states():
        check_cell(key, c, states=[s for s in old.states(0) if s[0] == 0])
    g41.expect_failure('state list cut to the X side', few_states)

    def guard():
        cell_guard('1056,4,1')
    g41.expect_failure('cell guard on the key 1056,4,1', guard)

    def other_cell():
        check_cell('1056,5,0', c)
    g41.expect_failure('certificate used in the cell (5,0)', other_cell)

    def raised_target():
        bad = json.loads(json.dumps(c))
        bad['target'] += 4
        check_entry(key, bad)
    g41.expect_failure('claimed bound raised by four', raised_target)

    def claim_lower():
        bad = json.loads(json.dumps(c))
        bad['target'] -= 4
        check_cell(key, bad)
    g41.expect_failure('claimed bound lowered by four', claim_lower)

    def one_entry():
        check_file({key: c})
    g41.expect_failure('certificate file with the entry t=1056 only', one_entry)

    def missing_leaf():
        bad = json.loads(json.dumps(c))
        bad['leaves'] = [l for l in bad['leaves'] if l['fix'].get('k0') != 512]
        check_cell(key, bad)
    g41.expect_failure('weight leaves with wt(q+M)=512 removed', missing_leaf)

    def split_k512():
        bad = json.loads(json.dumps(c))
        leaf = next(l for l in bad['leaves'] if l['fix'] == {'m0': 496, 'k0': 512})
        leaf['split'] = [{'kind': ['Ulev', 82], 'cert': leaf.pop('plain')}]
        check_cell(key, bad)
    g41.expect_failure('fibre split at a node with wt(q+M)=512', split_k512)

    def objective_f():
        g50.pin_states(list(old.states(0)), objective_fn=lambda st: st[0] * st[4])
    g41.expect_failure('objective that counts only the J one at z=0', objective_f)

    if tied is None:
        print('  (the controls of the tied constants need --l1 and --l1n and were skipped)')
    else:
        def wrong_l1n():
            tie_constants(*tied, l1n_const=11744)
        g41.expect_failure('constant L1N=11744 against the enumeration', wrong_l1n)


def main():
    t0 = time.time()
    args = sys.argv[1:]
    tied = None
    if '--l1' in args and '--l1n' in args:
        tied = (args[args.index('--l1') + 1], args[args.index('--l1n') + 1])
        dist, largest = tie_constants(*tied)
        print(f'record weights by n\': {RECORD_H}; class 232: {H232}; largest L1N by nE: {largest} '
              f'(read from the enumeration)')
        model = model_distribution()
        scaled = {k: Fraction(v, 264) for k, v in dist.items()}
        assert scaled == model, 'the enumeration and the model of class 232 give different distributions'
        print(f'  the distribution of (nE, a, L1E, L1N) over 264 records equals 264 times that of the model '
              f'1+s3+s4 with q=s2 ({len(model)} values, recomputed here by orbits of planes)')
    else:
        print('record weights and L1N NOT tied to the program outputs (run with --l1 and --l1n, as '
              'verify_top11_c51.sh does)')
    states = list(old.states(0))
    print(f'local states: {g50.pin_states(states)}, bits and objective pinned; new rows pinned on '
          f'{pin_rows(states)} states')
    levels, low = six_bit_facts()
    print(f'six-bit facts: Gamma_2 on the levels of s (points, weight) {levels}; {low} nonzero words of weight '
          f'at most 3 all have degree at least 5')
    print(f'random fibre test: {random_fibre_test()} random (q, M, f, u) passed')
    for t in (992, 1056):
        for m0 in (496, 528):
            print(f'  t={t} wt M={m0}: cell floors {cell_floors(t, m0)}; admissible h {admissible(m0, RECORD_H)}')
    cert = json.loads((HERE / 'top11_c51.json').read_text())
    check_file(cert)
    print('cell (5,1), fibre split and level gap for (M,u) of top11_c51.md')
    print('   t   leaves   largest leaf bound   bound on w   r10lp.md')
    for key in sorted(cert, key=lambda s: int(s.split(',')[0])):
        best, bound, n = check_entry(key, cert[key])
        t = int(key.split(',')[0])
        print(f'{t:5d}   {n:6d}   {float(best):18.4f}   {bound:10d}   {(828, 872)[t == 1056]:8d}')
    if '--no-controls' not in sys.argv:
        controls(cert, tied)
    print(f'all certificates verified in exact arithmetic, time {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
