"""Random-data test of the two lemmas of top11_rows.md.  This is a test, not a proof: the proofs are in the note.

Each sample is a random balanced function on twelve bits, normalized as in allranks.md and linear11.md:
frequencies (a,c), C and D congruent to 1 mod 4 after a common signed character, X=(C-D)/2, Z=(C+D)/2,
and coordinates (a',z) on the eleven-bit frequency space with z spanning the radical of T=X/2 mod 2.
Samples whose T has a radical of dimension other than one are skipped.  No Walsh bound is assumed, so only
the 2-adic structure is tested.  The digits f,g,m,u on both sides are computed exactly as the local states of
check_r10pairs.py define them.

  Lemma A.  On each side zeta=f+u+qm has degree at most four and fourth part Gamma2(P+Q),
            where Q is the polar of q and P the common polar of M and L.
  Lemma B.  u_X+u_Z+ML and f_X+f_Z are quadratic, hence zeta_X+zeta_Z+(M+q)(L+q) is quadratic.
            The note proves this for e=0 and, in a remark, for e=1.  Both parities are tested.

Negative controls: f_X alone has fourth part Gamma2(Q), which differs from Gamma2(P+Q) when P is nonzero,
and u_X+u_Z and zeta_X+zeta_Z without their correction terms are cubic.  Both must be seen.

Run python3 check_top11_lemmas.py [seed] [samples].  Needs NumPy.
"""
import sys
from itertools import combinations

import numpy as np

n = 12
N = 1 << n
POP = np.array([bin(i).count('1') for i in range(N)], dtype=np.int64)


def fwht(v):
    v = v.astype(np.int64).copy()
    h = 1
    while h < len(v):
        v = v.reshape(-1, 2, h)
        a, b = v[:, 0, :] + v[:, 1, :], v[:, 0, :] - v[:, 1, :]
        v = np.stack([a, b], axis=1).reshape(-1)
        h *= 2
    return v


def mobius(t):
    t = (np.asarray(t).astype(np.int64) & 1).astype(np.uint8).copy()
    h = 1
    while h < len(t):
        t = t.reshape(-1, 2, h)
        t[:, 1, :] ^= t[:, 0, :]
        t = t.reshape(-1)
        h *= 2
    return t


def degree(t):
    nz = np.nonzero(mobius(t))[0]
    return -1 if len(nz) == 0 else int(POP[nz].max())


def part(t, d):
    """Monomials of degree d of the algebraic normal form, as sorted index tuples."""
    a = mobius(t)
    return {tuple(i for i in range(10) if x >> i & 1) for x in np.nonzero(a)[0] if POP[x] == d}


def gamma2(pairs):
    out = set()
    for a, b in combinations(sorted(pairs), 2):
        if len(set(a) | set(b)) == 4:
            out ^= {tuple(sorted(set(a) | set(b)))}
    return out


def half_rank(pairs):
    B = np.zeros((10, 10), dtype=np.int64)
    for i, j in pairs:
        B[i, j] = B[j, i] = 1
    return (10 - len(kernel_gf2(B))) // 2


def relabel(F, K):
    k = K.shape[0]
    bits = (np.arange(1 << k)[:, None] >> np.arange(k)) & 1
    idx = (((bits @ K.T) % 2) << np.arange(k)).sum(axis=1)
    return F[idx]


def kernel_gf2(B):
    m = B.shape[0]
    M = B.copy() % 2
    piv, r = [], 0
    for c in range(m):
        p = next((i for i in range(r, m) if M[i, c]), None)
        if p is None:
            continue
        M[[r, p]] = M[[p, r]]
        for i in range(m):
            if i != r and M[i, c]:
                M[i] ^= M[r]
        piv.append(c)
        r += 1
    vecs = []
    for fc in [c for c in range(m) if c not in piv]:
        v = np.zeros(m, dtype=np.int64)
        v[fc] = 1
        for i, pc in enumerate(piv):
            if M[i, fc]:
                v[pc] = 1
        vecs.append(v)
    return vecs


def sample(rng):
    while True:
        f = np.zeros(N, dtype=np.uint8)
        f[rng.permutation(N)[:N // 2]] = 1
        W = fwht(1 - 2 * f.astype(np.int64))
        assert np.all(W % 4 == 0)
        par = (W // 4) & 1
        b = sum(1 << i for i in range(n) if par[1 << i])
        if b == 0 or not np.array_equal(par, POP[np.arange(N) & b] & 1):
            continue
        ker, span = [], {0}
        for v in range(1, N):
            if POP[v & b] & 1 or v in span:
                continue
            ker.append(v)
            span |= {s ^ v for s in span}
            if len(ker) == n - 1:
                break
        e1 = next(v for v in range(1, N) if POP[v & b] & 1)
        K = np.array([[(c >> r) & 1 for c in ker + [e1]] for r in range(n)], dtype=np.int64)
        Wn = relabel(W, K)
        assert np.array_equal((Wn // 4) & 1, (np.arange(N) >> 11) & 1)
        M = 1 << 11
        C, D = (Wn[:M] + Wn[M:]) // 4, (Wn[M:] - Wn[:M]) // 4
        ind = ((C % 4) == 3).astype(np.int64)
        s0 = int(ind[0])
        lam = sum(1 << i for i in range(11) if ind[1 << i] ^ s0)
        sg = 1 - 2 * ((POP[np.arange(M) & lam] & 1) ^ s0)
        C, D = C * sg, D * sg
        assert np.all(C % 4 == 1) and np.all(D % 4 == 1)
        X, Z = (C - D) // 2, (C + D) // 2
        T = (X // 2) & 1
        assert degree(T) <= 2
        a = mobius(T)
        B = np.zeros((11, 11), dtype=np.int64)
        for i in range(11):
            for j in range(i + 1, 11):
                B[i, j] = B[j, i] = a[(1 << i) | (1 << j)]
        rad = kernel_gf2(B)
        if len(rad) != 1:
            continue
        rv = int((rad[0] << np.arange(11)).sum())
        basis, span = [], {0, rv}
        for v in range(1, M):
            if v not in span:
                basis.append(v)
                span |= {s ^ v for s in span}
                if len(basis) == 10:
                    break
        K2 = np.array([[(c >> r) & 1 for c in basis + [rv]] for r in range(11)], dtype=np.int64)
        Xn, Zn = relabel(X, K2), relabel(Z, K2)
        h = 1 << 10
        e = int(((Xn[h] // 2) ^ (Xn[0] // 2)) & 1)
        return Xn[:h], Xn[h:], Zn[:h], Zn[h:], e


def digits(X0, X1, Z0, Z1, e):
    """Labels of the local states of check_r10pairs.py, position by position."""
    q = (X0 // 2) & 1
    t = q ^ e
    assert np.array_equal((X1 // 2) & 1, t)
    fX, gX = ((X0 - 2 * q) // 4) % 2, ((X1 - 2 * t) // 4) % 2
    M = fX ^ gX
    wX = (X0 + X1) * (1 - 2 * M) - 2 if e else X0 - X1 - 4 * M
    assert np.all(wX % 8 == 0)
    uX = (wX // 8) % 2
    a, b = (1 - 2 * q) * Z0, (1 - 2 * t) * Z1
    fZ, gZ = ((a - 1) // 4) % 2, ((b - 1) // 4) % 2
    L = fZ ^ gZ
    wZ = Z0 - (1 - 2 * e) * Z1 - 4 * L
    assert np.all(wZ % 8 == 0)
    uZ = (wZ // 8) % 2
    return q, fX, uX, M, fZ, uZ, L


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 2027
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    rng = np.random.default_rng(seed)
    seen = {'e0': 0, 'e1': 0, 'ctrl_top': 0, 'ctrl_u': 0, 'ctrl_zeta': 0}
    for s in range(count):
        X0, X1, Z0, Z1, e = sample(rng)
        q, fX, uX, M, fZ, uZ, L = digits(X0, X1, Z0, Z1, e)
        Q, P = part(q, 2), part(M, 2)
        assert degree(q) == 2 and degree(M) <= 2 and degree(L) <= 2 and part(L, 2) == P
        G = gamma2(P ^ Q)
        zX, zZ = fX ^ uX ^ (q & M), fZ ^ uZ ^ (q & L)
        assert degree(zX) <= 4 and degree(zZ) <= 4, 'Lemma A: degree'
        assert part(zX, 4) == G and part(zZ, 4) == G, 'Lemma A: fourth part'
        seen['ctrl_top'] += part(fX, 4) != G
        line = f'sample {s}: e={e}, (i,j)=({half_rank(P)},{half_rank(P ^ Q)}), Lemma A holds'
        assert degree(fX ^ fZ) <= 2, 'f_X+f_Z'
        assert degree(uX ^ uZ ^ (M & L)) <= 2, 'u_X+u_Z+ML'
        assert degree(zX ^ zZ ^ ((M ^ q) & (L ^ q))) <= 2, 'Lemma B'
        seen['ctrl_u'] += degree(uX ^ uZ) > 2
        seen['ctrl_zeta'] += degree(zX ^ zZ) > 2
        line += ', Lemma B holds'
        seen['e%d' % e] += 1
        print(line, flush=True)
    print('samples with e=0:', seen['e0'], ' with e=1:', seen['e1'])
    print('controls: f_X top differs from Gamma2(P+Q) in', seen['ctrl_top'], 'samples;',
          'u_X+u_Z cubic in', seen['ctrl_u'], 'and zeta_X+zeta_Z cubic in', seen['ctrl_zeta'], 'samples')
    assert seen['e0'] > 0 and seen['e1'] > 0, 'both parities must be sampled'
    assert seen['ctrl_top'] > 0 and seen['ctrl_u'] > 0 and seen['ctrl_zeta'] > 0, 'a control was not seen'
    print('all lemma tests passed')


if __name__ == '__main__':
    main()
