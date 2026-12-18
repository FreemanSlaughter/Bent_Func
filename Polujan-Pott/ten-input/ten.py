"""Exact checks for the ten-input Polujan--Pott V.1 example.

Integers encode little-endian binary vectors, bit 0 first.
Rows in the following tables are indexed by a. Entries are matrix columns.
Python 3.10 or later, standard library only.
"""
from collections import Counter
from itertools import combinations, permutations, product

P = ((6, 4, 3), (1, 4, 2), (1, 4, 2), (7, 3, 2))
Q = ((2, 3, 6), (4, 7, 6), (3, 2, 5), (1, 2, 6))
T = ((0, 0, 0), (0, 2, 3), (0, 1, 2), (3, 2, 1))
Y, Z = range(4), range(8)
basis = (1, 2, 4)


def require(ok, name):
    if not ok:
        raise AssertionError(name)


def lin(columns, x):
    v = 0
    for i, c in enumerate(columns):
        if x >> i & 1:
            v ^= c
    return v


def dot(x, y):
    return (x & y).bit_count() % 2


def L(u, a):
    return dot(u, lin((2, 1), a)) + 2*dot(u, lin((3, 2), a))


def H(a, p, b):
    return dot(p, lin(P[a], b)) + 2*dot(p, lin(Q[a], b))


def F(x, y):
    u, p = x & 3, x >> 2
    a, b = y & 3, y >> 2
    return L(u, a) ^ H(a, p, b) ^ int(b == 7)


def G(x, y):
    return F(x, y) ^ lin(T[y & 3], y >> 2)


def shifts(y):
    i, j, k, l, m = [(y >> r) & 1 for r in range(5)]
    c = j*k + 2*i*k + 4*i*j
    e = l + 2*m + 8*i + 16*j
    h = (i*k ^ j*k ^ j*l ^ i*m) + 2*(i*k ^ i*l ^ i*m ^ j*m)
    return c, e, h


def check_design():
    for mask in (1, 2, 3):
        values = set()
        for y in range(32):
            column = sum(dot(mask, F(1 << j, y) ^ F(0, y)) << j
                         for j in range(5))
            values.add(column)
        require(len(values) == 32, "Maiorana-McFarland permutation")
    for y, z in product(range(32), repeat=2):
        c, _, h = shifts(y)
        d, e, k = shifts(z)
        for x in range(32):  # x is the sum of the two x coordinates
            require(G(x, y ^ z) == F(x ^ c ^ d ^ e, y ^ z) ^ h ^ k, "incidence")
    print("3 component permutations. All 32768 incidence identities hold.")


def check_spectra():
    for f in (F, G):
        values = [f(x >> 5, x & 31) for x in range(1024)]
        for mask in (1, 2, 3):
            anf = [dot(mask, v) for v in values]
            walsh = [1 - 2*v for v in anf]
            for i in range(10):
                for a in range(1024):
                    b = a | (1 << i)
                    if a != b:
                        anf[b] ^= anf[a]
                        va, vb = walsh[a], walsh[b]
                        walsh[a], walsh[b] = va + vb, va - vb
            require(max(a.bit_count() for a, v in enumerate(anf) if v) == 4,
                    "component degree")
            require(all(abs(v) == 32 for v in walsh), "Walsh spectrum")
        print(f"{f.__name__}: all three components have degree 4 and Walsh magnitude 32.")


def check_structures():
    for f in (F, G):
        table = [f(x >> 5, x & 31) for x in range(1024)]
        good = []
        for v in range(1024):
            c = table[v] ^ table[0]
            col = [table[(1 << i) ^ v] ^ table[1 << i] ^ c for i in range(10)]
            if all(table[x ^ v] ^ table[x] ^ c == lin(col, x)
                   for x in range(1024)):
                good.append(v)
        require(good == [0, 32, 64, 96], "affine derivative directions")
        print(f"{f.__name__} directions with affine derivative: {good}")


def rank(cols):
    basis_by_pivot = {}
    for v in cols:
        while v:
            j = v.bit_length()
            if j not in basis_by_pivot:
                basis_by_pivot[j] = v
                break
            v ^= basis_by_pivot[j]
    return len(basis_by_pivot)


def check_small_tables():
    # The hand proof uses only these low-rank differences and kernels.
    matrices = {}
    for a in Y:
        matrices[f"P{a}"] = P[a]
        matrices[f"Q{a}"] = Q[a]
        matrices[f"W{a}"] = tuple(i ^ j for i, j in zip(P[a], Q[a]))

    def difference(i, j):
        return tuple(x ^ y for x, y in zip(matrices[i], matrices[j]))

    pairs = list(combinations(matrices, 2))
    low = [{frozenset((i, j)) for i, j in pairs if rank(difference(i, j)) == r}
           for r in (0, 1)]
    require(low[0] == {frozenset(("P1", "P2"))}, "repetition")
    expected = [("W0", "Q1"), ("Q1", "Q3"), ("W2", "P3")]
    require(low[1] == set(map(frozenset, expected)), "rank-one differences")
    for i, j, v in (("P0", "W3", 1), ("P0", "P1", 2), ("Q0", "Q1", 4)):
        require([b for b in Z if not lin(difference(i, j), b)] == [0, v],
                "fixed kernel")
    candidates = [c for c in product(Z, repeat=3)
                  if all(dot(c[i], q[j]) == dot(c[j], q[i])
                         for q in Q for i, j in combinations(range(3), 2))]
    require(candidates == [(0, 0, 0)], "eliminate C")
    print("One repetition, three rank-one differences, three fixed kernels. Only C=0.")


def pack(words):
    return sum(w << (2*i) for i, w in enumerate(words))


def unit(i, j, x):
    return (x >> i & 1) << j


def check_stabilizer():
    # H_a(U p,b) = M H_{pi(a)}(p,D b), with U = A^{-1}.
    # Both unknown matrices are now linear in the equations.
    def equations(form):
        return pack(form(a, p, b) for a, p, b in product(Y, basis, basis))
    left = [equations(lambda a, p, b: H(a, unit(i, j, p), b))
            for i, j in product(range(3), repeat=2)]
    ranks = Counter()
    for pi in permutations(Y):
        for e in permutations((1, 2, 3)):
            M = (0,) + e
            right = [equations(lambda a, p, b: M[H(pi[a], p, unit(i, j, b))])
                     for i, j in product(range(3), repeat=2)]
            r = rank(left + right)
            ranks[r] += 1
            identity = pi == M == (0, 1, 2, 3)
            require(r == (17 if identity else 18), "bilinear stabilizer rank")
    print(f"Ranks for 144 pairs of permutations: {dict(sorted(ranks.items()))}")


def check_linear_conditions():
    # Nine basis vectors for linear endomorphisms in three dimensions.
    maps = [lambda x, i=i, j=j: unit(i, j, x)
            for i, j in product(range(3), repeat=2)]
    # Nine basis vectors for affine functions of a into three bits.
    shifts = [lambda a, i=i, e=e: e if not i or (a & i) else 0
              for i, e in product((0, 1, 2), basis)]
    # Terms L(Kp,a) + R(p) from the u coordinate and the affine output shift.
    noise = []
    for i, j in product(range(3), range(2)):
        noise.append(pack(L(unit(i, j, p), a) for a, p in product(Y, basis)))
        noise.append(pack(unit(i, j, p) for a, p in product(Y, basis)))
    pairs = ((1, 2), (1, 4), (2, 4))

    def p_part(s):
        return pack(H(a, p, s(a)) for a, p in product(Y, basis))

    def sq_part(s):
        # The coefficient of b_i b_j in the difference of b0 b1 b2 is the
        # remaining coordinate of s. The pair consists of unit vectors.
        return pack(int(bool(s(a) & (7 ^ i ^ j))) for a in Y for i, j in pairs)

    def mixed(C):
        return pack(H(a, C(i), j) ^ H(a, C(j), i) for a in Y for i, j in pairs)

    mat = noise + [p_part(s) | (sq_part(s) << 24) for s in shifts]
    mat += [mixed(C) << 24 for C in maps]
    r = rank(mat)
    require(r == 30, "p and quadratic terms")
    print(f"Rank for p and quadratic b terms: {r} of 30")
    # T_a b = H_a(t_a,b) + L(Kb,a) + R(b).
    last = noise + [pack(H(a, t(a), b) for a, b in product(Y, basis))
                    for t in shifts]
    target = pack(lin(T[a], b) for a, b in product(Y, basis))
    r, ra = rank(last), rank(last + [target])
    require((r, ra) == (18,19), "inconsistent linear terms")
    print(f"Final system rank {r}, augmented rank {ra}.")


def check_witness():
    r, s = (5, 1, 0, 4), (0, 1, 4, 5)
    vals = [lin(P[a], r[a]) ^ lin(Q[a], s[a]) for a in Y]
    require(vals == [5]*4, "dual certificate translations")
    for i, j in product(range(3), range(2)):
        terms = [dot(1, L(unit(i, j, r[a]), a)) ^
                 dot(2, L(unit(i, j, s[a]), a)) for a in Y]
        require(sum(terms) % 2 == 0, "dual certificate shear")
        terms = [dot(1, unit(i, j, r[a])) ^
                 dot(2, unit(i, j, s[a])) for a in Y]
        require(sum(terms) % 2 == 0, "dual certificate linear terms")
    vals = [dot(1, lin(T[a], r[a])) ^ dot(2, lin(T[a], s[a])) for a in Y]
    require(vals == [0, 0, 1, 0], "dual certificate target")
    print("Dual witness gives 0 on all columns and 1 on the target.")


if __name__ == "__main__":
    check_design()
    check_spectra()
    check_structures()
    check_small_tables()
    check_stabilizer()
    check_linear_conditions()
    check_witness()
