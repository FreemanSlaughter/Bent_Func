"""Shared helpers for the degree-ten all-rank checks (allranks10.md, rank4.md).

Functions on F_2^12 are NumPy int64 arrays of length 4096 indexed by the
integer whose bit i is coordinate i.  All transforms are exact integer
transforms.  Every array is int64 on purpose: no unsigned arithmetic occurs.
"""
import numpy as np

n = 12
N = 1 << n
IDX = np.arange(N, dtype=np.int64)
BIT = [((IDX >> i) & 1).astype(np.int64) for i in range(n)]
POP = np.array([bin(i).count("1") for i in range(N)], dtype=np.int64)


def fwht(v):
    """Unnormalized Walsh-Hadamard transform: out[a] = sum_x v[x] (-1)^(a.x)."""
    v = np.array(v, dtype=np.int64)
    m = len(v)
    h = 1
    while h < m:
        v = v.reshape(-1, 2, h)
        v = np.stack([v[:, 0, :] + v[:, 1, :], v[:, 0, :] - v[:, 1, :]], axis=1)
        h *= 2
    return v.reshape(-1)


def mobius_xor(v):
    """Truth table <-> ANF over F_2 (an involution)."""
    v = np.array(v, dtype=np.int64) & 1
    m = len(v)
    h = 1
    while h < m:
        v = v.reshape(-1, 2, h)
        v[:, 1, :] ^= v[:, 0, :]
        h *= 2
    return v.reshape(-1)


def mobius_int(v):
    """Integer multilinear coefficients y_S of v(a) = sum_S y_S a^S."""
    v = np.array(v, dtype=np.int64)
    m = len(v)
    h = 1
    while h < m:
        v = v.reshape(-1, 2, h)
        v[:, 1, :] -= v[:, 0, :]
        h *= 2
    return v.reshape(-1)


def zeta_int(coef):
    """Inverse of mobius_int: values from integer multilinear coefficients."""
    v = np.array(coef, dtype=np.int64)
    m = len(v)
    h = 1
    while h < m:
        v = v.reshape(-1, 2, h)
        v[:, 1, :] += v[:, 0, :]
        h *= 2
    return v.reshape(-1)


def degree(tt):
    """Algebraic degree of a truth table of length 2^m (-1 for zero)."""
    a = mobius_xor(tt)
    nz = np.nonzero(a)[0]
    if len(nz) == 0:
        return -1
    return int(POP[nz].max())


def top_part(tt, d):
    """ANF coefficient vector of the degree-d monomials of tt."""
    a = mobius_xor(tt)
    return a * (POP[: len(a)] == d).astype(np.int64)


def monomial_count(tt):
    """Number of ANF monomials of tt equal to one at each point (an integer)."""
    return zeta_int(mobius_xor(tt))


def e_sym(cnt, m):
    """e_m of 0/1 terms with cnt ones, modulo 2: C(cnt, m) mod 2 (Lucas)."""
    cnt = np.array(cnt, dtype=np.int64)
    assert (cnt >= 0).all()
    return ((cnt & m) == m).astype(np.int64)


def monomial(S):
    m = np.ones(N, dtype=np.int64)
    for i in S:
        m = m * BIT[i]
    return m


def gf2_rank(rows):
    """Rank over F_2 of a list of Python-int bit rows."""
    basis = {}
    rank = 0
    for r in rows:
        r = int(r)
        while r:
            h = r.bit_length() - 1
            if h in basis:
                r ^= basis[h]
            else:
                basis[h] = r
                rank += 1
                break
    return rank


def gf2_rank_matrix(M):
    """Rank over F_2 of a 0/1 matrix given as a 2-D array."""
    M = np.array(M, dtype=np.int64) & 1
    rows = []
    for row in M:
        r = 0
        for j in np.nonzero(row)[0]:
            r |= 1 << int(j)
        rows.append(r)
    return gf2_rank(rows)


def normal_form(k, typ):
    """(u, q) for parity rank 2k and type H, E, or B.

    Pairs (a_i, b_i) are bits (2i, 2i+1), and the radical bits are 2k..11.
    u = number of active pairs (an integer), q = u, u + 1, or u + z_1."""
    u = np.zeros(N, dtype=np.int64)
    for i in range(k):
        u += BIT[2 * i] * BIT[2 * i + 1]
    if typ == "H":
        q = u.copy()
    elif typ == "E":
        q = u + 1
    elif typ == "B":
        assert 2 * k < n
        q = u + BIT[2 * k]
    else:
        raise ValueError(typ)
    return u, q


def cases():
    """The seventeen (k, type) cases."""
    out = []
    for k in range(1, 7):
        for typ in "HEB":
            if k == 6 and typ == "B":
                continue
            out.append((k, typ))
    return out


def weight_of_type(k, typ):
    return {"H": 2048 - 2 ** (11 - k), "E": 2048 + 2 ** (11 - k), "B": 2048}[typ]


def gamma(k, m):
    """Gamma_m = e_m(a_1 b_1, ..., a_k b_k) mod 2 = C(u, m) mod 2."""
    u, _ = normal_form(k, "H")
    return e_sym(u, m)


def random_poly(rng, deg, p=0.5):
    """Random Boolean function of degree at most deg (truth table)."""
    anf = (rng.random(N) < p).astype(np.int64)
    anf[POP > deg] = 0
    return mobius_xor(anf)


def random_invertible(rng, m=n):
    while True:
        M = rng.integers(0, 2, size=(m, m), dtype=np.int64)
        if gf2_rank_matrix(M) == m:
            return M


def random_degree10(rng, k, standard=False, max_tries=100):
    """Random f of degree ten with wt f = 0 mod 4 whose degree-ten part is
    dual to an alternating matrix A of rank 2k (the standard one, pairs
    (2i, 2i+1), if standard is set, otherwise a random congruent one).
    Returns (truth table, A)."""
    J = np.zeros((n, n), dtype=np.int64)
    for i in range(k):
        J[2 * i, 2 * i + 1] = J[2 * i + 1, 2 * i] = 1
    if standard:
        A = J
    else:
        M = random_invertible(rng)
        A = (M.T @ J @ M) % 2
    for _ in range(max_tries):
        anf = rng.integers(0, 2, size=N, dtype=np.int64)
        anf[POP >= 10] = 0
        for i in range(n):
            for j in range(i + 1, n):
                if A[i, j]:
                    anf[(N - 1) ^ (1 << i) ^ (1 << j)] = 1
        f = mobius_xor(anf)
        if int(f.sum()) % 4 == 0:
            return f, A
    raise RuntimeError("no sample with weight 0 mod 4")


def walsh_Y(f):
    """Y = W/8 for a truth table f.  Asserts that 8 divides every value."""
    W = fwht(1 - 2 * np.array(f, dtype=np.int64))
    assert (W % 8 == 0).all(), "W/8 is not integral"
    return W // 8


def add_three_flat(f, w, rng, max_tries=400000):
    """Return f + 1_V for a 3-flat V = p + <w, v2, v3> on which f is one
    exactly at p and p + w.  This keeps degree <= 10 and wt = 0 mod 4 and
    changes Y mod 2 by the affine function 1 + a.w (allranks10.md, section 9)."""
    f = np.array(f, dtype=np.int64)
    for _ in range(max_tries):
        p = int(rng.integers(N))
        if not (f[p] and f[p ^ w]):
            continue
        v2, v3 = (int(v) for v in rng.integers(1, N, size=2))
        pts = sorted({p ^ (w if i & 1 else 0) ^ (v2 if i & 2 else 0) ^ (v3 if i & 4 else 0)
                      for i in range(8)})
        if len(pts) == 8 and int(f[pts].sum()) == 2:
            g = f.copy()
            g[pts] ^= 1
            return g
    raise RuntimeError("no suitable 3-flat found")


def normalize(Y, k):
    """Y has parity Q = sum_{i<k} a_i b_i + affine (standard pairs).  Returns
    (Y o A, type) for an affine bijection A such that the parity of Y o A is
    the normal form normal_form(k, type)."""
    anf = mobius_xor(Y & 1)
    t = 0
    for i in range(k):
        if anf[1 << (2 * i + 1)]:
            t |= 1 << (2 * i)
        if anf[1 << (2 * i)]:
            t |= 1 << (2 * i + 1)
    Y1 = Y[IDX ^ t]
    anf = mobius_xor(Y1 & 1)
    lam = 0
    for j in range(2 * k, n):
        if anf[1 << j]:
            lam |= 1 << j
    kappa = int(anf[0])
    if lam == 0:
        return Y1, ("E" if kappa else "H")
    j0 = (lam & -lam).bit_length() - 1
    rest = lam ^ (1 << j0)
    flip = (POP[IDX & rest] & 1) ^ kappa
    Y2 = Y1[IDX ^ (flip << j0)]
    if j0 != 2 * k:
        d = ((IDX >> j0) & 1) ^ ((IDX >> (2 * k)) & 1)
        Y2 = Y2[IDX ^ (d << j0) ^ (d << (2 * k))]
    return Y2, "B"


def level1(Q, D1):
    """(wt Q, t0, L1) for parity Q and first digit D1 (0/1 int64 arrays):
    t0 = #{Q = 0, D1 = 1} and L1 = ||FT(Q (-1)^D1)||_1, so that S <= L1/8."""
    Q = np.array(Q, dtype=np.int64)
    D1 = np.array(D1, dtype=np.int64)
    g = Q * (1 - 2 * D1)
    assert set(np.unique(g).tolist()) <= {-1, 0, 1}
    return int(Q.sum()), int(((1 - Q) * D1).sum()), int(np.abs(fwht(g)).sum())


def slack1(Q, D1):
    """Level-one slack 2 min(L1/8, 9 wt Q) - wt Q - 28 t0 - 64, times 4.
    A negative value excludes the pair (Q, D1)."""
    wq, t0, L1 = level1(Q, D1)
    return min(L1, 72 * wq) - 4 * wq - 112 * t0 - 256
