"""Classification of the varying radical quartics at weight 580. See vary580.md.

Run python3 check_vary580.py in the degree-eleven folder with NumPy 2 and assertions enabled.
With the argument 'tables' it only prints the nine model tables for check_spaces580.cpp.
With the argument 'compare' it reads the output of that program and compares the counts.
"""
import sys
from collections import Counter
from itertools import product, combinations
import numpy as np

from check_vary568 import wh, word, restrictions
from check_r10pairs import Q, forms, gram, hr, mul, sq

W = 580
MODELS = [(232, 1), (260, 1), (264, 1), (268, 1), (272, 1), (272, 2), (272, 3), (276, 1), (276, 2)]
X = np.arange(1024)
PAR = np.bitwise_count(X) & 1


def p(v):
    return (np.bitwise_count(v).astype(int)+1)//2


def integer_model(b, j):
    """The integer word m and the cubic correction of each model, written out independently."""
    c = 0*X
    if b == 232:
        m = p(X)-1
    elif b == 260:
        m = p(X & 63)+p(X & 192)+p(X & 768)-2
    elif b == 264:
        m = p(X & 15)+p(X & 240)-p(X & 768)
    elif b == 268:
        m = p(X & 15)+p(X & 240)+p(X & 768)-2
    elif (b, j) == (272, 1):
        m = p(X & 63)-p(X & 192)+p(X & 768)
    elif (b, j) == (272, 2):
        m = p(X)-1
        c = np.bitwise_count(X & 63) & (X >> 7) & (1 ^ (X >> 6) ^ (X >> 8)) & 1
    elif (b, j) == (272, 3):
        m = p(X & 15)-p(X & 48)-p(X & 192)+p(X & 768)+1
    elif (b, j) == (276, 1):
        m = p(X & 48)+p(X & 192)+p(X & 768)-p(X & 15)
        c = ((X & 48) == 0)*(((X >> 6) ^ (X >> 9)) & 1)
    else:
        m = p(X & 15)+p(X & 48)+p(X & 192)+p(X & 768)-2
    return m, np.isin(m % 4, [0, 3]).astype(int) ^ c


def anf(f):
    a = np.array(f, dtype=np.uint8) & 1
    n = len(a).bit_length()-1
    for i in range(n):
        a = a.reshape(-1, 2, 1 << i)
        a[:, 1, :] ^= a[:, 0, :]
        a = a.reshape(-1)
    return a


def polar(f, n=10):
    a = anf(f)
    assert all(int(k).bit_count() <= 2 for k in np.flatnonzero(a))
    return [[int(a[(1 << i) | (1 << j)]) if i != j else 0 for j in range(n)] for i in range(n)]


def rank2(M):
    rows = [sum(v << k for k, v in enumerate(r)) for r in M]
    r = 0
    for bit in range(len(M)):
        piv = [i for i in range(r, len(rows)) if rows[i] >> bit & 1]
        if piv:
            rows[r], rows[piv[0]] = rows[piv[0]], rows[r]
            rows = [v ^ rows[r] if i != r and v >> bit & 1 else v for i, v in enumerate(rows)]
            r += 1
    return r


def check_models():
    """Each model has degree four, fourth part Gamma(pol(m mod 2)) and nonsingular polar."""
    out = []
    for b, j in MODELS:
        m, B = integer_model(b, j)
        assert np.array_equal(B, word(b, j)) and B.sum() == b
        G = polar(m % 2)
        assert rank2(G) == 10
        a = anf(B)
        for k in np.flatnonzero(a):
            assert int(k).bit_count() <= 4
        for idx in combinations(range(10), 4):
            i, j2, k, l = idx
            pf = (G[i][j2] & G[k][l]) ^ (G[i][k] & G[j2][l]) ^ (G[i][l] & G[j2][k])
            assert a[sum(1 << t for t in idx)] == pf
        out.append(B)
    print('Nine models of weights', [b for b, _ in MODELS], 'have fourth part Gamma(Q), Q nonsingular')
    return out


def admissible():
    """Product floors by the rank of pol L and the resulting pairs (d, wt L)."""
    floor, eight = {}, {}
    for f in forms():
        d = 2*hr(f)
        if d:
            v = gram(tuple(sorted(mul(sq(Q), f))))
            floor[d] = min(floor.get(d, 1024), v)
            if d == 8:
                e = 2*hr(set(f) ^ set(Q))
                eight[e] = min(eight.get(e, 1024), v)
    assert floor == {2: 32, 4: 42, 6: 42, 8: 40, 10: 50}
    # At rank eight the product weighs 50, allowed by the floors at complementary ranks 2, 4, 6.
    assert eight == {2: 40, 4: 50, 6: 50, 8: 58, 10: 56}
    pairs = []
    for d in range(2, 11, 2):
        for m in (512-(512 >> (d//2)), 512, 512+(512 >> (d//2))):
            if (W-m) % 2 == 0 and (W-m)//2 >= floor[d]:
                pairs.append((d, m))
    assert pairs == [(2, 256), (2, 512), (4, 384), (6, 448), (8, 480)]
    print('Product floors', floor, 'admissible (rank, weight) of L', pairs)
    # Minimal transverse weight: peak W-2b at least sqrt(wt L), and peak 20 forces wt L<=248.
    allowed = [b for b in range(232, 300, 4) if (W-2*b)**2 >= 256 and W-2*b != 20]
    assert allowed == list(range(232, 280, 4))
    assert sorted({b for b, _ in MODELS}) == [232, 260, 264, 268, 272, 276]
    return pairs


def flats(B, w=W):
    """All affine eight-flats L with wt(B+L)=w-wt B, with the absolute peak of the transform of
    L(-1)^B. There are 697004 flats."""
    h = wh(1-2*B)
    target = w-2*int(B.sum())
    n = 0
    out = []
    for i in range(1, 1024):
        j = np.arange(i+1, 1024)
        j = j[(i ^ j) > j]
        for a, c in product([1, -1], repeat=2):
            n += len(j)
            for v in j[h[0]+a*h[i]+c*h[j]+a*c*h[i ^ j] == 4*target]:
                v = int(v)
                D4 = h+a*h[X ^ i]+c*h[X ^ v]+a*c*h[X ^ v ^ i]
                L = (((np.bitwise_count(X & i) & 1) == (a < 0)) &
                     ((np.bitwise_count(X & v) & 1) == (c < 0))).astype(np.uint8)
                D = wh(L*(1-2*B))
                assert np.array_equal(4*D, D4) and L.sum() == 256
                assert (B ^ L).sum() == w-B.sum() and D[0] == target
                out.append((L, int(abs(D).max())))
    assert n == 697004
    return out


def fwht(a):
    n = a.shape[1]
    h = 1
    while h < n:
        a = a.reshape(a.shape[0], -1, 2, h)
        a = np.stack([a[:, :, 0, :]+a[:, :, 1, :], a[:, :, 0, :]-a[:, :, 1, :]], axis=2)
        a = a.reshape(a.shape[0], n)
        h *= 2
    return a


HAD = [fwht(np.eye(1 << k, dtype=np.int64)).astype(np.int8) for k in range(8)]


def quadratic_signs(vals, target, chunk=4096):
    """Every quadratic sign S on the listed space, S=1 at the origin, whose signed sum of vals is
    -target. The list vals is in doubling order with vals[0]=0. On a new coset the sign is the
    old sign times an arbitrary affine sign. Relative to the most negative total, a coset with
    signed sum s loses A+s where A is its absolute sum. Integer arithmetic only."""
    n = len(vals)
    assert vals[0] == 0

    def go(signs, budget):
        size = signs.shape[1]
        if size == n:
            yield from signs[budget == 0]
            return
        k = size.bit_length()-1
        new = vals[size:2*size]
        A = int(abs(new).sum())
        corr = fwht(signs.astype(np.int64)*new)
        for e in (1, -1):
            loss = A+e*corr
            i, l = np.nonzero(loss <= budget[:, None])
            for s in range(0, len(i), chunk):
                ii, ll = i[s:s+chunk], l[s:s+chunk]
                child = np.concatenate([signs[ii], e*signs[ii]*HAD[k][ll]], axis=1)
                yield from go(child, budget[ii]-loss[ii, ll])

    yield from go(np.ones((1, 1), dtype=np.int8), np.array([int(abs(vals).sum())-target]))


def bent(s):
    t = fwht(np.array(s, dtype=np.int64)[None, :])[0]
    return bool(np.all(t*t == len(s)))


def eight_spaces(F, target):
    """All 174251 linear eight-spaces of frequencies, as annihilators of planes, whose absolute
    sum of F away from the origin reaches the target. Yields F on the space in doubling order."""
    G = wh(abs(F))
    n = 0
    for i in range(1, 1024):
        j = np.arange(i+1, 1024)
        j = j[(i ^ j) > j]
        n += len(j)
        if not len(j):
            continue
        A = (G[0]+G[i]+G[j]+G[i ^ j])//4
        for v in j[A >= target]:
            inside = X[((np.bitwise_count(X & i) | np.bitwise_count(X & int(v))) & 1) == 0]
            order = sorted((int(a) for a in inside if a), key=lambda a: -abs(int(F[a])))
            pts = [0]
            seen = {0}
            for a in order:
                if a not in seen:
                    pts += [q ^ a for q in pts]
                    seen.update(pts)
            assert len(pts) == 256 and set(pts) == set(map(int, inside))
            assert abs(F[pts]).sum() >= target
            yield F[pts]
    assert n == 174251


def signed(B, w=W):
    """Ranks four, six and eight. Returns spaces reaching the absolute bound, signs attaining
    the target, and the bent ones among them, for each rank."""
    b = int(B.sum())
    F = wh(B)
    assert F[0] == b
    F[0] = 0
    out = []
    for d in (4, 6, 8):
        m = 512-(512 >> (d//2))
        assert (w-2*b)**2 >= m
        target = b+(1 << (d//2))*(b+m-w)
        spaces = matches = good = 0
        for vals in (restrictions(F, d, target) if d < 8 else eight_spaces(F, target)):
            spaces += 1
            for s in quadratic_signs(vals, target):
                assert s[0] == 1 and s.astype(int) @ vals == -target
                matches += 1
                good += bent(s)
        out.append((spaces, matches, good))
    return out


def twelve_point_maps():
    """Adjacent transpositions of the twelve points for odd subsets modulo complements."""
    maps = []
    for i in range(9):
        t = ((X >> i) ^ (X >> (i+1))) & 1
        maps.append(X ^ (t << i) ^ (t << (i+1)))
    maps.append(X ^ ((((X >> 9) & 1) ^ PAR) << 9))       # tenth coordinate and the parity point
    maps.append(np.where(PAR == 1, X, X ^ 1023))          # parity point and the last point
    return maps


def seven_point_maps():
    """Adjacent transpositions of the seven points of the first block of the weight-260 model."""
    maps = []
    for i in range(5):
        t = ((X >> i) ^ (X >> (i+1))) & 1
        maps.append(X ^ (t << i) ^ (t << (i+1)))
    maps.append(X ^ ((((X >> 5) & 1) ^ (np.bitwise_count(X & 63) & 1)) << 5))
    return maps


def single_orbit(B, maps, words, rep):
    for g in maps:
        assert sorted(g) == list(range(1024)) and np.array_equal(B[g], B)
    keys = {np.packbits(L).tobytes(): k for k, L in enumerate(words)}
    assert len(keys) == len(words)
    start = keys[np.packbits(rep.astype(np.uint8)).tobytes()]
    seen, stack = {start}, [start]
    while stack:
        L = words[stack.pop()]
        for g in maps:
            k = keys[np.packbits(L[g]).tobytes()]
            if k not in seen:
                seen.add(k)
                stack.append(k)
    assert len(seen) == len(words)


def representative(name, B, m, L, weights, hist):
    b = int(B.sum())
    assert (b, int((B ^ L).sum()), int(L.sum())) == weights
    # Eleven-bit word J=B+zL by brute force: weight, degree, fourth part and radical.
    J = np.r_[B, B ^ L]
    assert J.sum() == W
    a = anf(J)
    G = polar(m % 2)
    for k in np.flatnonzero(a):
        assert int(k).bit_count() <= 4
    for idx in combinations(range(11), 4):
        if 10 in idx:
            pf = 0
        else:
            i, j, k, l = idx
            pf = (G[i][j] & G[k][l]) ^ (G[i][k] & G[j][l]) ^ (G[i][l] & G[j][k])
        assert a[sum(1 << t for t in idx)] == pf
    P = polar(L)
    S = [[G[i][j] ^ P[i][j] for j in range(10)] for i in range(10)]
    assert (rank2(G), rank2(P), rank2(S)) == (10, 2, 8)
    # Every affine transverse section by direct counting.
    sections = Counter()
    for s in range(1024):
        ell = np.bitwise_count(X & s) & 1
        u = int((B ^ (ell & L)).sum())
        v = int((B ^ ((1 ^ ell) & L)).sum())
        assert u+v == W and min(u, v) >= b
        sections[min(u, v)] += 1
    assert dict(sections) == hist
    print('Class', name, 'section weights', weights[:2], 'rank pair (1,4), lighter parallel section by slope',
          sorted(sections.items()))


# Flats matching the zero frequency, their peaks, and (spaces, signs, bent signs) at ranks 4, 6, 8.
EXPECTED = {
    (232, 1): (16632, {116: 16632}, [(14652, 7920, 0), (792, 16632, 0), (1705, 7920, 0)]),
    (260, 1): (35, {60: 35}, [(127, 6, 0), (617, 0, 0), (2479, 0, 0)]),
    (264, 1): (50, {60: 20, 116: 30}, [(47, 0, 0), (262, 0, 0), (211, 0, 0)]),
    (268, 1): (30, {116: 30}, [(75, 0, 0), (452, 0, 0), (1306, 0, 0)]),
    (272, 1): (0, {}, [(43, 0, 0), (161, 0, 0), (99, 0, 0)]),
    (272, 2): (0, {}, [(63, 0, 0), (231, 0, 0), (413, 0, 0)]),
    (272, 3): (1, {60: 1}, [(11, 0, 0), (87, 0, 0), (127, 0, 0)]),
    (276, 1): (3, {60: 1, 116: 2}, [(35, 0, 0), (112, 0, 0), (934, 0, 0)]),
    (276, 2): (0, {}, [(0, 0, 0), (106, 0, 0), (199, 0, 0)]),
}


def compare():
    """Read the output of check_spaces580 and compare it with the table above."""
    lines = [line.split() for line in sys.stdin if line.startswith('model')]
    two = [t for t in lines if t[5] == '2']
    lines = [t for t in lines if t[5] != '2']
    assert len(lines) == 27 and len(two) == 9
    for k, t in enumerate(two):
        b, j = MODELS[k]
        assert [int(t[i]) for i in (1, 3, 7, 10)] == [k+1, b, EXPECTED[b, j][0], 0]
    for k, t in enumerate(lines):
        b, j = MODELS[k//3]
        d = 4+2*(k % 3)
        target = b+(1 << (d//2))*(b+512-(512 >> (d//2))-W)
        got = tuple(int(t[i]) for i in (1, 3, 5, 7, 9, 12, 14))
        assert got == (k//3+1, b, d, target)+EXPECTED[b, j][2][k % 3], (got, k)
    print('The independent enumeration agrees on all 36 rows')


def main():
    admissible()
    tables = check_models()
    expected = EXPECTED
    minimal = {}
    for (b, j), B in zip(MODELS, tables):
        found = flats(B)
        peaks = Counter(pk for _, pk in found)
        rows = signed(B)
        assert (len(found), dict(peaks), rows) == expected[b, j]
        minimal[b, j] = [L for L, pk in found if pk == W-2*b]
        assert all(good == 0 for _, _, good in rows)
        print('Weight', b, 'model', j, 'flats', len(found), 'peaks', dict(sorted(peaks.items())),
              'minimal', len(minimal[b, j]), '| ranks 4,6,8 (spaces, signs, bent signs)', rows)
    assert {k: len(v) for k, v in minimal.items() if v} == {(232, 1): 16632, (260, 1): 35}

    # The two classes.
    m, B = integer_model(232, 1)
    s3 = sum(np.bitwise_count(X) == k for k in range(11) if (k*(k-1)*(k-2)//6) % 2)
    s4 = sum(np.bitwise_count(X) == k for k in range(11) if (k*(k-1)*(k-2)*(k-3)//24) % 2)
    assert np.array_equal(B, 1 ^ s3 ^ s4)
    L = (X & 1)*(1 ^ (np.bitwise_count(X & 62) & 1))
    single_orbit(B, twelve_point_maps(), minimal[232, 1], L)
    representative('A', B, m, L, (232, 348, 256),
                   {232: 4, 264: 20, 268: 20, 276: 40, 280: 100, 284: 240, 288: 600})
    m, B = integer_model(260, 1)
    L = (1 ^ X ^ (X >> 1)) & (1 ^ X ^ (X >> 2)) & 1
    single_orbit(B, seven_point_maps(), minimal[260, 1], L)
    representative('B', B, m, L, (260, 320, 256),
                   {260: 20, 264: 24, 272: 4, 276: 36, 280: 120, 284: 240, 288: 580})
    print('Each minimal list is a single orbit: 16632 flats for class A, 35 for class B')
    controls(tables[0])


def controls(B):
    """The same routines at earlier weights must find the known classes."""
    # Weight 544: the rank-four model L=1+sigma_1+sigma_2 on four coordinates, with 792 copies.
    F = wh(B)
    F[0] = 0
    target = 232+4*(232+384-544)
    found = []
    for vals in restrictions(F, 4, target):
        found += [s for s in quadratic_signs(vals, target) if bent(s)]
    assert len(found) == 792
    e = np.bitwise_count(X & 15)
    L = np.isin(e, [0, 3, 4]).astype(int)
    assert (L.sum(), (B ^ L).sum()) == (384, 312)
    # Weight 560: the rank-eight class, 220 bent signs on eight-spaces.
    target = 232+16*(232+480-560)
    count = 0
    for vals in eight_spaces(F, target):
        count += sum(bent(s) for s in quadratic_signs(vals, target))
    assert count == 220
    # Weight 576: 13860 flats, all of peak 112, and weight 572: 7920 flats of peak 108.
    for w, n, pk in [(576, 13860, 112), (572, 7920, 108)]:
        found = flats(B, w)
        assert len(found) == n and {q for _, q in found} == {pk}
    print('Controls: 792 bent signs at weight 544 and rank 4, 220 at weight 560 and rank 8,',
          '13860 and 7920 flats at weights 576 and 572')


if __name__ == '__main__':
    if sys.argv[1:] == ['tables']:
        for b, j in MODELS:
            print(''.join(map(str, integer_model(b, j)[1])))
    elif sys.argv[1:] == ['compare']:
        compare()
    else:
        main()
