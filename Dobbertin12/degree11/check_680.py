"""Disjoint triples in the degree-nine calculation at weights 8 modulo 16.

Run from a temporary working directory. See verify_680.sh and nine680.md.
"""
from collections import Counter
from itertools import combinations

import numpy as np

import check_high656hi as phase
import check_nine648 as cuts

assert __debug__


def check_rank(T, expected):
    """Compute the polar dual to the third divided power directly from the ANF."""
    A = [int(u) for u in phase.anf(T) if int(u).bit_count() == 3]
    f = Counter(2047 ^ (u | v | w) for u, v, w in combinations(A, 3)
                if not ((u & v) | (v & w) | (w & u)))
    terms = [p for p, c in f.items() if c & 1]
    assert all(p.bit_count() == 2 for p in terms)
    rows = [sum(p ^ (1 << i) for p in terms if (p >> i) & 1) for i in range(11)]
    assert phase.rank(rows) == expected


def classify():
    for w in (680, 696):
        low = [r for r in cuts.survivors(w)[0] if r[1] < 288]
        assert low[0] == ('triples', 224, [(2, 0, (736-w)//2)])
        assert len(low) == 2 and low[1][:3] == ('boundary', 256, 64)
    assert {s for s in cuts.T10 if s % 32 == 16} == {
        4*s for s in cuts.S6[0]}
    for z, opts in cuts.T10.items():
        if z % 32 == 16:
            assert opts == {(2, 0, z//4)}
    X = np.arange(2048)
    A = cuts.G6[X % 64]
    Q = ((X >> 6) & (X >> 7) & 1) ^ ((X >> 8) & (X >> 9) & 1)
    large = [[(0, 36)], [(1, 20), (8, 20), (9, -28)],
             [(10, 20), (17, 20), (27, 20)], [(0, -20)]]
    for k in range(4):
        M = np.bitwise_count((X & (X >> 3)) & ((1 << k)-1)).astype(int) % 2
        F = cuts.wh(1-2*(A ^ M)[:64])
        assert [(h, int(s)) for h, s in enumerate(F) if abs(s) >= 20] == large[k]
        weights = sorted({736+sign*2*int(s) for s in F for sign in (-1, 1)})
        print('Cross rank', k, 'weights', *weights)
        for h, s in large[k]:
            L = (np.bitwise_count(h & X).astype(int) % 2) ^ (s < 0)
            T = A ^ ((X >> 10) & (Q ^ M ^ L))
            w = int(T.sum())
            G = phase.wh(1-2*T)
            assert w == 736-2*abs(s) and max(abs(G[1:])) == 2*w-896
            assert np.all(G)
            if w == 696:
                assert np.count_nonzero(abs(G) == 240) == [None, 6, 4, 0][k]
        # A reference phase. The even residue can have any other affine L.
        if k == 1:
            M ^= 1 ^ (X & 1) ^ ((X >> 3) & 1)
        T = A ^ ((X >> 10) & (Q ^ M))
        check_rank(T, 4)
        yield k, T


def write_screen(n, T, D, count, inc):
    """Encode the 8 polars and the restriction of every quadratic basis element."""
    phase.W = int(T.sum())
    d, B, get, top = phase.prepare(n)
    assert d == 11 and B.shape == (count, 2048) and B.sum(0).max() == inc
    p = get(0)
    M = np.stack([(get(1 << j) ^ p)[:, 0] for j in range(56)], axis=1)
    for j in range(55):
        assert np.all((get(1 << j) ^ p) == M[:, j, None])
    with open('h'+n, 'w') as f:
        print(d, inc, D, 240, count, len(phase.sj.weights), file=f)
        print(*phase.sj.weights, file=f)
        print(*phase.E.Y.ravel(), file=f)
        for a, b in zip(p, M):
            print(*a, *b, file=f)
        print(*T, file=f)


if __name__ == '__main__':
    for k, T in classify():
        n = str(k)
        terms = phase.anf(T)
        with open('gen'+n+'.in', 'w') as f:
            print(11, len(terms), *terms, file=f)
        with open('c'+n, 'w') as f:
            for a in range(1, 8):
                for b in range(1, 8):
                    print(a, 8*b, 1024, 3, file=f)
        w0 = 680 if k == 1 else 696
        D = 2*((7*w0 + 16 + 12*6 + 31)//32)
        assert D == (304 if k == 1 else 310)
        write_screen(n, T, D, 49, 16)
