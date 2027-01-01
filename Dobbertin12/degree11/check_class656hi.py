"""Degree nine, weight 656, minimum section at least 224: the five affine classes.
See class656hi.md.  Requires NumPy 2+ and the modules check_nine648, check_high640,
check_triples640 in this directory.
"""
import sys
from itertools import product
from collections import Counter

import numpy as np

import check_nine648 as cut
import check_triples640 as t640
from check_high640 import wh as wh640, par, aff, Search, sig, anf


def wh(f):
    """Walsh transform of a sign array.  Unsigned input would wrap -1 to 255."""
    f = np.asarray(f)
    assert f.dtype.kind == 'i' and abs(f).max() == 1 and abs(f).min() == 1, f.dtype
    return wh640(f.astype(np.int64))

W = 656
PEAK_T = 2 * W - 4 * 224        # 416, minimum section 224
PEAK_B = 2 * W - 4 * 256        # 288, minimum section 256
p6 = np.arange(64)
A6 = ((p6 % 8 == 0) ^ (p6 // 8 == 0)).astype(int)


# ------------------------------------------------------------------ the cut procedure
def cut_types():
    out, log = cut.survivors(W)
    assert out == [("factor", 128), ("factor", 192),
                   ("triples", 224, [(1, 0, 20), (1, 1, 20)]),
                   ("boundary", 256, 64, [(192, 192, 208)])], out
    # a factor section of weight 224 or 240 is not the minimum: the zero flat needs 3m <= 656
    assert 3 * 224 > W and 3 * 240 > W and W % 16 == 0
    # options for the nine-bit words delta(x)+quadratic of weights 192 and 208
    assert sorted(cut.D9[512 - 2 * 192]) == [(0, 0, 2), (0, 1, 2), (0, 2, 2), (1, 1, 4)]
    assert sorted(cut.D9[512 - 2 * 208]) == [(2, 0, 6)]
    assert 512 - 2 * 200 not in cut.D9
    return log


# ------------------------------------------------------------------ disjoint triples
def triples_census():
    """Second-section words B on the six triple bits, for every option (k,l) of the sum 160.
    l=0: internal pairs cleared and the cross matrix diagonal, every rank and linear mask.
    l=1: every quadratic on the kernel of the coupling form, for both classes of forms."""
    s2 = 1024 - 2 * (W - 224)
    opts = sorted(cut.T10[s2])
    assert opts == [(1, 0, 20), (1, 1, 20)]
    for rank0 in range(4):
        for c in range(64):
            B = A6 ^ par(p6 & (p6 >> 3) & ((1 << rank0) - 1)) ^ par(p6 & c)
            s = int((1 - 2 * B).sum())
            if abs(s) != 20:
                continue
            yield 1, (), B ^ int(s < 0)
    for d in [(1,), (9,)]:
        form = par(p6 & d[0])
        comp = [1 << j for j in range(6) if not (d[0] >> j & 1)] if d[0].bit_count() == 1 else None
        # kernel coordinates: five masks completing d to a basis
        I = []
        for j in range(6):
            if t640.rank(list(d) + I + [1 << j]) > 1 + len(I):
                I.append(1 << j)
        coord = sum(par(p6 & m) << r for r, m in enumerate(I))
        ker = form == 0
        assert sorted(coord[ker].tolist()) == list(range(32))
        X = np.arange(32)
        B0 = np.zeros(32, dtype=int)
        B0[coord[ker]] = A6[ker]
        mons = [m for m in range(1, 32) if m.bit_count() <= 2]
        V = np.array([(X & m == m).astype(int) for m in mons])
        Yc = np.arange(1 << len(mons))[:, None] >> np.arange(len(mons)) & 1
        Z = B0 ^ (Yc @ V % 2)
        sums = (1 - 2 * Z).sum(1)
        for f in np.flatnonzero(abs(sums) == 20):
            M = Yc[f] @ V % 2
            yield 1, d, A6 ^ M[coord] ^ int(sums[f] < 0)


def triples_all_l0():
    """Independent census for l=0: every quadratic correction on six bits, with no
    normalization.  Returns the second-section words passing the peak bound."""
    Q = cut.quadratics(6)
    a = np.uint64(int((A6.astype(np.uint64) << np.arange(64, dtype=np.uint64)).sum()))
    words = Q ^ a
    words = words[np.bitwise_count(words) == 22]          # sign sum +20
    tt = ((words[:, None] >> np.arange(64, dtype=np.uint64)) & np.uint64(1)).astype(np.int64)
    F = 1 - 2 * tt
    i = 1
    while i < 64:
        u = F.reshape(F.shape[0], -1, 2, i)
        s, t = u[:, :, 0].copy(), u[:, :, 1].copy()
        u[:, :, 0] = s + t
        u[:, :, 1] = s - t
        i *= 2
    # T = A + u(A+B+z1z2): nine-bit coefficients 4A^(a) +- 2B^(a) and +-2B^(a)
    Ah = wh(1 - 2 * A6)
    ok = (np.abs(F) <= 52).all(1)
    ok &= (2 * np.abs(Ah[1:]) + np.abs(F[:, 1:]) <= 52).all(1)
    return words[ok], tt[ok]


def orbits_l0(words, tt):
    """Orbits of second-section words under translations on u=1 and the linear maps
    preserving delta(x)+delta(y)."""
    perms = [p6 ^ (1 << j) for j in range(6)]
    for i, j in product(range(6), repeat=2):
        if i != j and i // 3 == j // 3:
            perms.append(p6 ^ ((p6 >> j & 1) << i))
    perms.append((p6 >> 3) | ((p6 & 7) << 3))
    order = np.argsort(words)
    sw = words[order]
    parent = np.arange(len(words))

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    pw = np.uint64(1) << np.arange(64, dtype=np.uint64)
    for g in perms:
        img = (tt[:, g].astype(np.uint64) * pw).sum(1).astype(np.uint64)
        pos = np.searchsorted(sw, img)
        assert np.all(sw[pos] == img)                     # the set is invariant
        for i, j in enumerate(order[pos]):
            a, b = find(i), find(int(j))
            if a != b:
                parent[a] = b
    roots = {}
    for i in range(len(words)):
        roots.setdefault(find(i), []).append(i)
    return list(roots.values())


def triple_word(k, d, B):
    T = t640.word(k, d, B)
    n = 7 + len(d) + 2 * k
    assert np.array_equal(T, np.tile(T[:1 << n], 2048 >> n))
    return T[:1 << n]


# ------------------------------------------------------------------ boundary
N9 = 512
t9 = np.arange(N9)
x9 = t9 % 8
Y9 = [(t9 >> (3 + i)) & 1 for i in range(6)]            # a,b,c,d,e,f
Z9 = (x9 == 0).astype(int)


def mixed(cols, idx):
    out = np.zeros(N9, dtype=int)
    for m, j in zip(cols, idx):
        out ^= par(x9 & m) & Y9[j]
    return out


def boundary_census():
    """Pure polars ab, cd, ab+cd.  Mixed columns of the first correction on c,d,e,f and of the
    second on a,b,e,f.  Feasibility of each section is decided by its Walsh magnitudes."""
    def feasible(base, idx, target):
        good = set()
        for cols in product(range(8), repeat=len(idx)):
            if (abs(wh(1 - 2 * (base ^ mixed(cols, idx)))) == target).any():
                good.add(cols)
        return good
    ok1 = feasible(Z9 ^ (Y9[0] & Y9[1]), (2, 3, 4, 5), 128)
    ok2 = feasible(Z9 ^ (Y9[2] & Y9[3]), (0, 1, 4, 5), 128)
    rank1 = {c for c in product(range(8), repeat=4) if len(set(c) - {0}) == 1}
    assert ok1 == rank1 and ok2 == rank1 and len(rank1) == 105
    pairs = 0
    for c1 in sorted(ok1):
        f = Z9 ^ (Y9[0] & Y9[1]) ^ mixed(c1, (2, 3, 4, 5))
        for c2 in sorted(ok2):
            g = Z9 ^ (Y9[2] & Y9[3]) ^ mixed(c2, (0, 1, 4, 5))
            h = Z9 ^ f ^ g
            third = bool((abs(wh(1 - 2 * h)) == 96).any())
            assert third == (c1[2:] == c2[2:])          # the e,f columns cancel
            if not third:
                continue
            pairs += 1
            mu1, mu2 = max(c1), max(c2)
            if mu1 != 1 or mu2 not in (1, 2):
                continue                                 # GL(3,2) on x
            yield f, g, h
    assert pairs == 7 * 6 * 9 + 7 * 57


def completions(col, target):
    Wc = wh(1 - 2 * col)
    for i in np.flatnonzero(abs(Wc) == target):
        yield col ^ aff(9)[i] ^ int(Wc[i] < 0)


def boundary_words():
    total = 0
    keep = {}
    drop = np.array([i for i in range(2048) if not (i >> 7 & 3)])      # e=f=0
    for f, g, h in boundary_census():
        for a, b, c in product(completions(f, 128), completions(g, 128), completions(h, 96)):
            total += 1
            T = np.concatenate([Z9, a, b, c])
            assert T.sum() == W
            if abs(wh(1 - 2 * T)[1:]).max() > PEAK_B:
                continue
            # every survivor ignores e and f
            idx = np.arange(2048)
            assert np.array_equal(T, T[idx ^ 128]) and np.array_equal(T, T[idx ^ 256])
            core = T[drop]
            keep[core.tobytes()] = core
    return total, list(keep.values())


def b0():
    """delta(x)+s[ab+(1+x1)c]+t[cd+(1+x2)a]+st(a+c) on bits x(3),a,b,c,d,s,t."""
    v = np.arange(512)
    x1, x2 = v & 1, v >> 1 & 1
    a, b, c, d, s, t = [(v >> i) & 1 for i in range(3, 9)]
    return ((v & 7) == 0) ^ s & (a & b ^ (1 ^ x1) & c) ^ t & (c & d ^ (1 ^ x2) & a) ^ s & t & (a ^ c)


# ------------------------------------------------------------------ classes
def classify(words):
    S = {}
    for t in words:
        w = sig(t)
        for U, H in S.get(w, []):
            if H.solve(t):
                break
        else:
            S.setdefault(w, []).append((t, Search(t)))
    return [a for v in S.values() for a in v]


def describe(t):
    """Weight, minimum section, and the weights of the second cut, all from Walsh transforms."""
    n = len(t).bit_length() - 1
    T = np.tile(t, 2048 >> n)
    low, F = cut.sections(T)
    m = int(low.min())
    x = np.arange(2048)
    a0 = 1 + int(np.argmax(abs(F[1:])))
    side = (np.bitwise_count(x & a0) & 1) == (0 if F[a0] > 0 else 1)
    U = T[side]
    assert U.sum() == m
    lowU, FU = cut.sections(U)
    return int(T.sum()), m, int(lowU.min())


TRIPLES = [(1, (), [1, 9]), (1, (), [2, 8, 9, 18]), (1, (), [0, 9, 18, 36]), (1, (9,), [])]


def triple_model(i):
    k, d, M = TRIPLES[i]
    q = np.zeros(64, dtype=int)
    for m in M:
        q ^= (p6 & m) == m
    return triple_word(k, d, A6 ^ q)


def models():
    """The five representatives on their core coordinates, in the order b0, t0, t1, t2, t3."""
    out = [("b0", b0().astype(int))] + [("t%d" % i, triple_model(i)) for i in range(4)]
    for name, t in out:
        assert t.dtype.kind == 'i' and set(np.unique(t).tolist()) == {0, 1}
    return out


if __name__ == "__main__":
    for line in cut_types():
        print(line)
    # disjoint triples
    cand = list(triples_census())
    cnt = Counter((k, d) for k, d, B in cand)
    kept = [(k, d, B) for k, d, B in cand
            if abs(wh(1 - 2 * t640.word(k, d, B))[1:]).max() <= PEAK_T]
    cntk = Counter((k, d) for k, d, B in kept)
    print("triples: candidates", dict(cnt), "within the peak bound", dict(cntk))
    assert dict(cnt) == {(1, ()): 6, (1, (9,)): 32} and cntk == cnt
    C = classify([triple_word(k, d, B) for k, d, B in kept])
    assert len(C) == 4
    reps = [triple_model(i) for i in range(4)]
    found = set()
    for t, H in C:
        hit = [i for i, r in enumerate(reps) if len(r) == len(t) and sig(r) == sig(t) and H.solve(r)]
        assert len(hit) == 1
        found.add(hit[0])
    assert found == {0, 1, 2, 3}
    words, tt = triples_all_l0()
    orb = orbits_l0(words, tt)
    assert len(orb) == 3
    target = []
    for i in range(3):
        k, d, M = TRIPLES[i]
        q = np.zeros(64, dtype=int)
        for m in M:
            q ^= (p6 & m) == m
        target.append(int(((A6 ^ q).astype(np.uint64) << np.arange(64, dtype=np.uint64)).sum()))
    sizes = []
    for i in range(3):
        hit = [o for o in orb if target[i] in set(words[o].tolist())]
        assert len(hit) == 1
        sizes.append(len(hit[0]))
    assert sum(sizes) == len(words)
    print("triples without coupling, all quadratic corrections:", len(words),
          "words in three orbits of sizes", sizes)
    # boundary
    total, bw = boundary_words()
    Cb = classify(bw)
    print("boundary: completions", total, "distinct words within the peak bound", len(bw),
          "classes", len(Cb))
    assert len(Cb) == 1 and Cb[0][1].solve(b0().astype(int))
    # the representatives
    for name, t in models():
        w, m, r = describe(t)
        H = Search(t)
        V, o = H.solve(t, True)
        deg = max(i.bit_count() for i in anf(t))
        print("Model", name, "core", H.d, "weight", w, "m", m, "r", r, "automorphisms", o, anf(t))
        assert w == W and deg == 3 and m == (256 if name == "b0" else 224)
        assert r == (64 if name == "b0" else 112) or name != "b0"
    print("Five classes at weight 656 with minimum section at least 224")
