"""Varying radical at weight 584 in the rank-ten quartic family. See vary584v.md.

Run  python3 check_vary584v.py          for the classification checks,
     python3 check_vary584v.py --dump   to print the indicator transforms of the
                                        twelve cores through weight 280 for
                                        the independent scan check_spaces584v.cpp.
Needs NumPy 2 and the earlier degree-eleven checkers in the same directory.
Keep assertions enabled.
"""
import pathlib
import re
import sys
from collections import Counter
from itertools import combinations, product

import numpy as np

from check_r10pairs import Q, forms, gram, hr, mul, sq
from check_vary544 import spaces
from check_vary552 import wh
from check_vary568 import restrictions
from check_vary576 import W as earlier_core, signs

WEIGHT = 584
HERE = pathlib.Path(__file__).parent
X = np.arange(1024)
WT = np.bitwise_count(X).astype(int)
CORES = [(232, 1), (260, 1), (264, 1), (268, 1), (272, 1), (272, 2), (272, 3),
         (276, 1), (276, 2), (280, 1), (280, 2), (280, 3),
         (284, 1), (284, 2), (284, 3), (284, 4), (284, 5)]


def bit(i):
    """Coordinate x_i, i=1..10, as a truth table."""
    return (X >> (i-1)) & 1


def half(u):
    return (np.bitwise_count(u).astype(int)+1)//2


def core(b, j):
    """Representative ten-bit quartic of weight b, model j, and a quadratic with polar Q."""
    paired = np.bitwise_count(X & (X >> 1) & 341).astype(int) & 1
    if b == 284:
        rows = re.findall(r'^ \{([0-9,]+)\},$', (HERE/'model284.hpp').read_text(), flags=re.M)
        assert len(rows) == 5
        v = np.bitwise_count(X & (X >> 1) & 341).astype(int) >> 1 & 1
        for i in map(int, rows[j-1].split(',')):
            v ^= (X & i) == i
        return v.astype(int), paired
    B = earlier_core(b, j)
    if b == 280:
        return B, paired
    m = {(232, 1): half(X)-1,
         (260, 1): half(X & 63)+half(X & 192)+half(X & 768)-2,
         (264, 1): half(X & 15)+half(X & 240)-half(X & 768),
         (268, 1): half(X & 15)+half(X & 240)+half(X & 768)-2,
         (272, 1): half(X & 63)-half(X & 192)+half(X & 768),
         (272, 2): half(X)-1,
         (272, 3): half(X & 15)-half(X & 48)-half(X & 192)+half(X & 768)+1,
         (276, 1): -half(X & 15)+half(X & 48)+half(X & 192)+half(X & 768),
         (276, 2): half(X & 15)+half(X & 48)+half(X & 192)+half(X & 768)-2}[b, j]
    return B, m % 2


def anf(f):
    f = f.copy() % 2
    for i in range(10):
        f = f.reshape(-1, 2, 1 << i)
        f[:, 1, :] ^= f[:, 0, :]
        f = f.reshape(-1)
    return f


def polar(f):
    """Polar matrix of a word, read from its second differences at the origin."""
    M = np.zeros((10, 10), dtype=int)
    for i, j in combinations(range(10), 2):
        M[i, j] = M[j, i] = f[0] ^ f[1 << i] ^ f[1 << j] ^ f[(1 << i) | (1 << j)]
    return M


def rank(M):
    basis = []
    for row in M:
        v = int(''.join(map(str, row % 2)), 2)
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    return len(basis)


def check_core(b, j):
    """Weight, degree, and fourth part Γ(Q) of a core, directly from its truth table."""
    B, q = core(b, j)
    assert B.sum() == b
    coefficient = anf(B)
    assert max(int(m).bit_count() for m in np.flatnonzero(coefficient)) == 4
    a = anf(q)
    assert max(int(m).bit_count() for m in np.flatnonzero(a)) == 2
    P = polar(q)
    assert rank(P) == 10
    for c in combinations(range(10), 4):
        i, k, l, n = c
        pfaffian = (P[i, k]*P[l, n]+P[i, l]*P[k, n]+P[i, n]*P[k, l]) % 2
        assert coefficient[sum(1 << t for t in c)] == pfaffian
    return B, q


def product_floors():
    """Admissible (polar rank of L, wt L) from 584 = wt L + 2 wt(B(1+L))."""
    counts = Counter()
    for p in forms():
        counts[2*hr(p), 2*hr(set(p) ^ set(Q)), gram(tuple(sorted(mul(sq(Q), p))))] += 1
    assert sum(counts.values()) == 512
    floors = {d: min(f for i, j, f in counts if i == d) for d in range(2, 11, 2)}
    assert floors == {2: 32, 4: 42, 6: 42, 8: 40, 10: 50}
    admissible = []
    for d in range(2, 11, 2):
        weights = {512-(512 >> (d//2)), 512+(512 >> (d//2))}
        if d < 10:
            weights.add(512)
        for m in sorted(weights):
            rest = WEIGHT-m
            if rest >= 0 and rest % 2 == 0 and rest//2 >= floors[d]:
                admissible.append((d, m, rest//2))
    assert admissible == [(2, 256, 164), (2, 512, 36), (4, 384, 100), (6, 448, 68), (8, 480, 52)]
    print('Product floors', floors)
    print('Admissible (rank, wt L, wt B(1+L)):', admissible)
    return counts


def vector_form(v):
    return [1 << i for i in range(10) if v >> i & 1]


def rank_eight(counts):
    """Normal forms with rank(pol L)=8 and product floor at most 52."""
    assert {(j, f) for i, j, f in counts if i == 8 and f <= 52} == {(2, 40), (4, 50), (6, 50)}
    QM = np.zeros((10, 10), dtype=int)
    for m in Q:
        i, j = [k for k in range(10) if m >> k & 1]
        QM[i, j] = QM[j, i] = 1
    tested = Counter()
    for p in forms():
        if hr(p) != 4 or gram(tuple(sorted(mul(sq(Q), p)))) > 52:
            continue
        PM = np.zeros((10, 10), dtype=int)
        for m in p:
            i, j = [k for k in range(10) if m >> k & 1]
            PM[i, j] ^= 1
            PM[j, i] ^= 1
        kernel = [v for v in range(1, 1024)
                  if not ((PM @ np.array([v >> k & 1 for k in range(10)])) % 2).any()]
        assert len(kernel) == 3
        n1, n2 = (np.array([v >> k & 1 for k in range(10)]) for v in kernel[:2])
        # Q is nondegenerate on the radical of pol L.
        assert (n1 @ QM @ n2) % 2 == 1
        # The linear forms Q(n,.) cut out the complement x. Their product is the
        # volume form y1 y2 of the radical plane.
        l1 = sum(1 << k for k in range(10) if (QM @ n1)[k] % 2)
        l2 = sum(1 << k for k in range(10) if (QM @ n2)[k] % 2)
        eta = mul(vector_form(l1), vector_form(l2))
        sixth = mul(mul(sq(Q), p), eta)
        G = np.zeros((10, 10), dtype=int)
        for i, j in combinations(range(10), 2):
            G[i, j] = G[j, i] = int(1023 in mul(sixth, [(1 << i) | (1 << j)]))
        # Rank eight on the quotient by l1,l2: the linear Gram block of each
        # y section of B(1+L) is nonsingular.
        assert rank(G) == 8
        tested[2*hr(set(p) ^ set(Q))] += 1
    assert tested == {2: 9, 4: 21, 6: 5}
    print('Rank eight, floor at most 52: complementary ranks', dict(tested),
          'radical nondegenerate, section Gram rank 8')

    # Final algebra. Eight bits, ten points 0, units, all-ones, G = J-I.
    G = 1-np.eye(8, dtype=int)
    y = np.arange(256)
    ybits = (y[:, None] >> np.arange(8)) & 1
    sigma2 = (np.bitwise_count(y).astype(int)*(np.bitwise_count(y).astype(int)-1)//2) % 2
    zero = np.flatnonzero(sigma2 == 0)
    assert len(zero) == 136
    ten = [0]+[1 << i for i in range(8)]+[255]
    assert all(sigma2[t] == 0 for t in ten)
    planes = nonsingular = 0
    weights = Counter()
    for u in range(1, 256):
        for v in range(u+1, 256):
            if u ^ v < v:
                continue
            planes += 1
            a = ybits[u]
            c = ybits[v]
            Wm = (np.outer(a, c)+np.outer(c, a)) % 2
            Q8 = (G+Wm) % 2
            guv = (int(u).bit_count()*int(v).bit_count()+int(u & v).bit_count()) % 2
            assert (rank(Q8) == 8) == (guv == 0)
            if guv:
                continue
            nonsingular += 1
            assert np.array_equal((Q8 @ G @ Q8) % 2, G)
            # B12 = 1 + sum_{i<j} Q8_ij x_i x_j is the only word with polar Q8
            # equal to one on the ten points.
            form = ((ybits @ np.triu(Q8, 1)*ybits).sum(axis=1)) % 2
            B12 = 1 ^ form
            assert all(B12[t] == 1 for t in ten)
            weights[int(B12[zero].sum())] += 1
    assert planes == 10795 and 32 not in weights and min(weights) > 32
    print('Rank eight, last case:', nonsingular, 'of', planes,
          'planes keep Q nonsingular, weights of B12 on L=0:', sorted(weights.items()))


def subset_of(x):
    """Odd subset of twelve positions attached to a core point, containing position 12."""
    s = [i+1 for i in range(10) if x >> i & 1]
    if len(s) % 2:
        s.append(11)
    return frozenset(s+[12])


def permute(perm):
    """Affine action of a permutation of the twelve positions on the core."""
    out = np.zeros(1024, dtype=int)
    for x in range(1024):
        t = {perm[i] for i in subset_of(x)}
        if 12 not in t:
            t = set(range(1, 13))-t
        out[x] = sum(1 << (i-1) for i in t if i <= 10)
    assert sorted(out) == list(range(1024))
    return out


def orbit(words, maps):
    seen = {w.tobytes() for w in words}
    todo = list(words)
    while todo:
        w = todo.pop()
        for g in maps:
            v = w[g]
            if v.tobytes() not in seen:
                seen.add(v.tobytes())
                todo.append(v)
    return seen


def rank_two():
    found = {}
    for b, j in CORES:
        B, _ = core(b, j)
        h = wh(1-2*B)
        target = WEIGHT-2*b
        assert target**2 >= 256
        n = 0
        peaks = Counter()
        flats = []
        for i in range(1, 1024):
            js = np.arange(i+1, 1024)
            js = js[(i ^ js) > js]
            for a, c in product([1, -1], repeat=2):
                n += len(js)
                for v in js[h[0]+a*h[i]+c*h[js]+a*c*h[i ^ js] == 4*target]:
                    D = h[X]+a*h[X ^ i]+c*h[X ^ v]+a*c*h[X ^ v ^ i]
                    assert not (D % 4).any()
                    peak = int(abs(D).max()//4)
                    peaks[peak] += 1
                    if peak == target:
                        par = lambda u: np.bitwise_count(X & u).astype(int) & 1
                        flats.append(((par(i) == (a < 0)) & (par(int(v)) == (c < 0))).astype(int))
        assert n == 697004
        found[b, j] = (dict(peaks), flats)
        print('Rank two, core', b, 'model', j, 'required D(0)', target,
              'matches by peak', dict(peaks), 'minimal', len(flats))
    assert all(not flats for key, (_, flats) in found.items() if key != (232, 1))
    flats = found[232, 1][1]
    assert len(flats) == 13860
    B, _ = core(232, 1)
    L = bit(1)*(1 ^ bit(2) ^ bit(3) ^ bit(4) ^ bit(5))
    gens = [permute({**{i: i for i in range(1, 13)}, 1: 2, 2: 1}),
            permute({i: i % 12+1 for i in range(1, 13)})]
    assert all(np.array_equal(B, B[g]) for g in gens)
    orb = orbit([L], gens)
    assert orb == {f.tobytes() for f in flats} and len(orb) == 13860
    print('Rank two: the 13860 minimal flats at 232 are one orbit of the twelve-point permutations')
    return L


def quadratic_from_sign(points, s):
    """The word L whose sign has normalized transform 2^(-d/2) s on the listed space."""
    d = len(points).bit_length()-1
    total = np.zeros(1024, dtype=int)
    for p, value in zip(points, s):
        total += int(value)*(1-2*(np.bitwise_count(X & p).astype(int) & 1))
    assert set(np.unique(abs(total)).tolist()) == {1 << (d//2)}
    return ((1-total//(1 << (d//2)))//2).astype(int)


def spaces_with_points(F, d, target):
    """All linear d-spaces R of slopes with sum of |F| over R at least target, as point
    lists ordered along a basis. Same five-plus-five projection as restrictions() in
    check_vary568.py, which returns only the values. F[0] must be zero."""
    H = abs(F).reshape(32, 32)
    for a in range(max(0, d-5), min(5, d)+1):
        low = np.array(list(spaces(5, a)))
        for Y in spaces(5, d-a):
            # Least coset representatives of Y. They form a linear complement.
            reps = np.array(sorted({min(i ^ j for j in Y) for i in range(32)}))
            assert {int(r ^ s) for r in reps for s in reps} == set(reps.tolist())
            sums = H[np.array(Y)[None, :] ^ reps[:, None], :].sum(axis=1)
            cap = sums.max(axis=0)
            cap[0] = sums[0, 0]
            loss = np.zeros((32, 32), dtype=int)
            loss[reps, :] = cap-sums
            for U in low[cap[low].sum(axis=1) >= target]:
                budget = cap[U].sum()-target
                tracks = np.zeros((1, 1), dtype=int)
                spent = np.zeros(1, dtype=int)
                for r in range(a):
                    new = tracks[:, None, :] ^ reps[None, :, None]
                    total = spent[:, None]+loss[new, U[1 << r:2 << r]].sum(axis=2)
                    i, k = np.where(total <= budget)
                    spent = total[i, k]
                    tracks = np.concatenate([tracks[i], new[i, k]], axis=1)
                for row in tracks:
                    pts = [int(u) | ((int(t) ^ y) << 5) for u, t in zip(U, row) for y in Y]
                    assert len(set(pts)) == 1 << d and abs(F[pts]).sum() >= target
                    yield pts


def higher_ranks():
    summary = {}
    minimal = {}
    for b, j in CORES:
        if b > 280:
            # 584-2b=16 is below the square root of 384 and 448.
            assert (WEIGHT-2*b)**2 < 384
            continue
        B, _ = core(b, j)
        F = wh(B)
        assert F[0] == b
        F[0] = 0
        for d in (4, 6):
            m = 512-(512 >> (d//2))
            assert (WEIGHT-2*b)**2 >= m
            target = b+(1 << (d//2))*(b+m-WEIGHT)
            count = quadratic = bent = 0
            direct = 0
            for values in restrictions(F, d, target):
                direct += 1
            for pts in spaces_with_points(F, d, target):
                count += 1
                for s in signs(F[pts], target):
                    quadratic += 1
                    assert int(s @ F[pts]) == -target
                    if abs(int(s.sum())) != 1 << (d//2):
                        assert s.sum() == 0
                        continue
                    bent += 1
                    L = quadratic_from_sign(pts, s)
                    assert L.sum() == m and (B ^ L).sum() == WEIGHT-b and rank(polar(L)) == d
                    D = wh(L*(1-2*B))
                    assert D[0] == WEIGHT-2*b
                    peak = int(abs(D).max())
                    summary.setdefault((b, j, d), Counter())[peak] += 1
                    if peak == D[0]:
                        minimal.setdefault((b, j, d), []).append(L)
            assert count == direct
            print('Core', b, 'model', j, 'rank', d, 'target', target, 'spaces', count,
                  'quadratic signs', quadratic, 'bent', bent,
                  'by peak of D', dict(summary.get((b, j, d), {})))
    assert set(minimal) == {(232, 1, 4), (260, 1, 4)}
    assert all(d == 4 for b, j, d in summary)

    # Class II at 232.
    B, _ = core(232, 1)
    found = minimal[232, 1, 4]
    assert len(found) == 9240 and len({L.tobytes() for L in found}) == 9240
    nae = lambda a, c, e: ((a+c+e) % 3 != 0).astype(int)
    L2 = nae(bit(1), bit(2), bit(3)) ^ nae(bit(4), bit(5), bit(6))
    gens = [permute({**{i: i for i in range(1, 13)}, 1: 2, 2: 1}),
            permute({i: i % 12+1 for i in range(1, 13)})]
    assert all(np.array_equal(B, B[g]) for g in gens)
    assert orbit([L2], gens) == {L.tobytes() for L in found}
    print('Rank four at 232: the 9240 minimal pairs are one orbit of the twelve-point permutations')

    # Class III at 260. Seven block positions x1..x6 and their parity.
    B, _ = core(260, 1)
    found = minimal[260, 1, 4]
    assert len(found) == 21 and len({L.tobytes() for L in found}) == 21
    s = bit(1)+bit(2)+bit(3)+bit(4)+bit(5)
    L3 = 1 ^ ((s*(s-1)//2) % 2)

    def block(perm):
        out = np.zeros(1024, dtype=int)
        for x in range(1024):
            v = [x >> i & 1 for i in range(6)]
            v.append(sum(v) % 2)
            w = [0]*7
            for i in range(7):
                w[perm[i]] = v[i]
            out[x] = (x & ~63) | sum(w[i] << i for i in range(6))
        assert sorted(out) == list(range(1024))
        return out

    gens = [block([1, 0, 2, 3, 4, 5, 6]), block([1, 2, 3, 4, 5, 6, 0])]
    assert all(np.array_equal(B, B[g]) for g in gens)
    assert orbit([L3], gens) == {L.tobytes() for L in found}
    print('Rank four at 260: the 21 minimal pairs are one orbit of the seven-point block permutations')
    return L2, L3


def representatives(L1, L2, L3):
    expected = {'I': (232, 352, 2, 10, 256, 120), 'II': (232, 352, 4, 6, 384, 120),
                'III': (260, 324, 4, 6, 384, 64)}
    histograms = {}
    for name, (b, j), L in [('I', (232, 1), L1), ('II', (232, 1), L2), ('III', (260, 1), L3)]:
        B, q = check_core(b, j)
        J = np.concatenate([B, B ^ L])
        assert J.sum() == WEIGHT
        # All 2048 transverse sections z = a.x + c, by brute force on eleven bits.
        weights = Counter()
        for a in range(1024):
            ell = np.bitwise_count(X & a).astype(int) & 1
            for c in (0, 1):
                weights[int((B ^ (L & (ell ^ c))).sum())] += 1
        D = wh(L*(1-2*B))
        assert weights == Counter((WEIGHT+int(s*v))//2 for v in D for s in (1, -1))
        data = (min(weights), WEIGHT-min(weights), rank(polar(L)), rank(polar(L) ^ polar(q)),
                int(L.sum()), int(abs(D).max()))
        assert data == expected[name] and D[0] == data[5]
        histograms[name] = tuple(sorted(Counter(abs(D).tolist()).items()))
        print('Class', name, 'sections', data[:2], 'rank pol L', data[2], 'rank pol L + Q', data[3],
              'wt L', data[4], 'number of sections of minimum weight', weights[min(weights)])
        print('   |D| histogram', histograms[name])
    assert len(set(histograms.values())) == 3


def dump():
    for b, j in CORES:
        if b <= 280:
            B, _ = core(b, j)
            print(b, j, *wh(B).tolist())


if __name__ == '__main__':
    if sys.argv[1:] == ['--dump']:
        dump()
        sys.exit()
    for key in CORES:
        check_core(*key)
    print('Seventeen cores through weight 284 have the stated weights and fourth part')
    rank_eight(product_floors())
    first = rank_two()
    second, third = higher_ranks()
    representatives(first, second, third)
