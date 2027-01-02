"""Exclude (320,128,32) at weight 728. See high728.md."""
import sys
from pathlib import Path
from collections import Counter
from functools import cache, reduce
from itertools import product
import operator
import numpy as np
import check_high640 as H
from check_high640 import wh, span, par
sys.path.insert(0, str(Path(__file__).resolve().parent / 'high704'))
from large import templates, insert, null, code, name, evaluate
if not __debug__:
    raise RuntimeError('Assertions required')

def have(v):
    """Try every sign choice up to overall sign at one frequency in units of 16."""
    for t in product([-1, 1], repeat=len(v) - 1):
        if max((abs(sum((a * b * (-1) ** (i & j).bit_count() for (i, a), b in zip(v, (-1, *t))))) for j in range(8))) <= 11:
            return True
    return False
ok = {k for k in range(256) if k & 1 and (not k & 16) and have([(i, 4) for i in range(8) if k >> i & 1] + [(4, 1)])}
assert len(ok) == 14

def dsets(r):
    """Slope spaces when the sign sums are 16 and three 64s opposite U."""
    F = [tuple(span(x)[1:]) for x in H.spaces(3, 2)]
    C = [()] + [(i,) for i in range(1, 8)] + F + [tuple(range(1, 8))]
    n = 1 << 3 - r
    G = [tuple((C.index(tuple(sorted((int(g[x]) for x in t)))) for t in C)) for g in H.gl]

    @cache
    def canon(x):
        return min((tuple((g[i] for i in x)) for g in G))
    L = [tuple(map(int, h)) for h in H.gl if all((i < n for i in h[:n])) and h[4] == 4]
    seen = set()
    for i in product(range(1, 15), repeat=n - 1):
        if canon(i) != i:
            continue
        U = tuple((sum((1 << a + 1 for a, t in enumerate(i) if t < 8 or x in C[t])) for x in range(1, 8)))
        for j in product(range(1, 8), repeat=7 - n):
            masks = [1 | u for u in U]
            for z, t in zip([i for i in range(n, 8) if i != 4], j):
                masks[t - 1] |= 1 << z
            if any((k not in ok for k in masks)):
                continue
            k = (0, *i, *j[:4 - n], 15, *j[4 - n:])
            if k in seen:
                continue
            for g in G:
                seen.add(tuple((g[u] for u in k)))
            if any((canon(tuple((k[q] for q in l))) < canon(k) for l in L)):
                continue
            yield [C[x] for x in k]

def pol(k):
    """Pure polars for the cases with at least one sign sum 48."""
    a, b, c, d, e = range(5)
    p, q, r = ([(a, c)] if k == 1 else [], [(a, b)], [(a, b), (c, d)]) if k < 2 else ([(a, b)], [(a, c)], [(a, b), (a, c), (d, e)])
    return [list(sorted((set(p) if z & 1 else set()) ^ (set(q) if z & 2 else set()) ^ (set(r) if z & 4 else set()))) for z in range(8)]

@cache
def options(k, bits, sm):
    M = [(i, 4) for i in bits]
    if k == 2:
        M.extend([(4, 1), (5, 1), (6, 1)])
    else:
        M.append((4, 1))
        if sm:
            M.append((5, 2))
    return have(M)

def systems2(k):
    """Slope spaces modulo changes of basis on the first triple."""
    C = [()] + [(i,) for i in range(1, 8)] + [tuple(span(b)[1:]) for b in H.spaces(3, 2)]
    G = [tuple((C.index(tuple(sorted((int(g[x]) for x in t)))) for t in C)) for g in H.gl]

    def rec(t):
        if len(t) == 8:
            for i in range(1, 8):
                bits = tuple([0] + [z for z in [1, 2, 3, 6, 7] if z != 6 or k != 2 if i in C[t[z]] or (k == 0 and z == 1 and (t[1] < 8))])
                if not options(k, bits, k != 2 and i in C[t[5]]):
                    return
            yield tuple((C[u] for u in t))
        else:
            z = len(t)
            for i in [0] if z == 4 or (k == 2 and z in (5, 6)) else range(1, 15 if k == 0 and z == 1 else 8):
                u = (*t, i)
                if any((tuple((g[j] for j in u)) < u for g in G)):
                    continue
                yield from rec(u)
    yield from rec((0,))

def template2(k, D):
    """Use the mixed matrix reduction of high704/large.py for these new polars."""
    P = pol(k)
    s = 4 + int(k == 2)
    B = [list(null(name(p)[:s], s)) for p in P]
    perp = [list(null(v, 3)) for v in D]
    C = list(null([code(z, x) for z in range(8) for x in perp[z]], 9))
    M = list(null([sum((code(z, x) << 9 * i for i in range(s) if u >> i & 1)) for z in range(8) for x in perp[z] for u in B[z]], 9 * s))
    J = []
    for j in range(s):
        for x in (1, 2, 4):
            J.append(sum((code(1 << k, x) << 9 * (a ^ b ^ j) for k in range(3) for a, b in P[1 << k] if j in (a, b))))
    for l in [5 - s]:
        for H0 in H.spaces(len(C), l):
            K = [reduce(operator.xor, [x for i, x in enumerate(C) if y >> i & 1]) for y in H0]
            U = {}
            for a in J + [x << 9 * i for x in K for i in range(s)]:
                insert(U, a)
            R = [a for a in M if insert(U, a)]
            for v in span(R):
                L = [v >> 9 * i & 511 for i in range(s)] + K
                for z in range(1, 8):
                    W = evaluate(L, z)
                    V = W[s:] + [reduce(operator.xor, [x for i, x in enumerate(W) if u >> i & 1], 0) for u in B[z]]
                    if set(span(V)) != {0, *D[z]}:
                        break
                else:
                    yield (P, L)

def col(P, L, k):
    """Try all affine completions modulo translations affine in the labels."""
    n = 3 + len(L)
    X = np.arange(1 << n)
    D = {}
    A = []
    base = (X & 7 == 0).astype(int)
    for z in range(8):
        f = base.copy()
        h = evaluate(L, z)
        for a, b in P[z]:
            f ^= X >> 3 + a & X >> 3 + b & 1
        for i, x in enumerate(h):
            f ^= par(x & X) & X >> i + 3
        A.append(f)
    sp = [wh(1 - 2 * f) for f in A]
    for i in range(len(L)):
        C = []
        for z in range(8):
            v = A[z] ^ A[z][X ^ 8 << i]
            C.append(sum((int(v[1 << j] ^ v[0]) << j for j in range(n))))
        for a in [0, 1, 2, 4]:
            insert(D, sum((C[z] << n * z for z in range(8) if a == 0 or z & a)))
    sums = [192, 64, 64, 64] + ([16, 64, 64, 64] if k == 3 else [48, 32, 64, 64] if k < 2 else [48, 48, 48, 64])
    ids = [[]] + [[int(t) for t in np.flatnonzero(abs(sp[z]) == sums[z]) if all((int(t) << n * z >> j & 1 == 0 for j in D))] for z in range(1, 8)]
    last = set(ids[7])
    for Y in product(*ids[1:7]):
        w = reduce(operator.xor, Y)
        if w not in last:
            continue
        t = np.concatenate([f ^ par(i & X) ^ int(g[i] < 0) for f, g, i in zip(A, sp, [0, *Y, w])])
        if max(abs(wh(1 - 2 * t)[1:])) <= 176:
            yield t

def test(k):
    tot = Counter()
    for r in [1, 2, 3] if k == 3 else [k]:
        for D in dsets(r) if k == 3 else systems2(k):
            tot['D'] += 1

            def choices():
                if k == 3:
                    yield from templates(r, D, False)
                    if r == 3:
                        yield from templates(r, D, True)
                else:
                    yield from template2(k, D)
            for P, L in choices():
                if len(L) < 5:
                    continue
                tot['PL'] += 1
                for v in col(P, L, k):
                    assert v.sum() == 728
                    tot['v'] += 1
    print(k, tot, flush=True)
    assert tot['v'] == 0
if __name__ == '__main__':
    for k in (3, 0, 1, 2):
        test(k)
