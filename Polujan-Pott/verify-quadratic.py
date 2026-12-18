"""Quadratic pairs for Polujan–Pott V.1. Python 3.10+, standard library only.

Use the polynomial basis 1, a, ..., a^(k-1) of K over F_2, least significant
bit first. Pack the four K coordinates x, y, z, t in successive k-bit slots,
where X=(x,y) and Y=(z,t). Output component i goes in bit i-1.
"""
from itertools import combinations, product


def check(test, label):
    if not test:
        raise AssertionError(label)


def field(k):
    # The period test also proves the quotient is a field.
    q = 1 << k
    modulus = (1 << k) | 0b11  # a^k + a + 1
    powers = [1]
    for _ in range(q - 1):
        u = powers[-1] << 1
        powers.append(u ^ modulus if u >= q else u)
    check(powers[-1] == 1 and set(powers) == set(range(1, q)), "primitive element")
    mul = [[0] * q for _ in range(q)]
    for i, x in enumerate(powers[:-1]):
        for j, y in enumerate(powers[:-1]):
            mul[x][y] = powers[(i + j) % (q - 1)]
    trace = []
    for x in range(q):
        s = 0
        for _ in range(k):
            s ^= x
            x = mul[x][x]
        check(s in (0, 1), "absolute trace")
        trace.append(s)
    return mul, trace


def truth_tables(k, mul, trace):
    q = 1 << k
    f = []
    for X in range(q*q):
        x, y = X % q, X // q
        w = mul[x][y]
        v = sum(trace[mul[1 << i][w]] << i for i in range(k))
        f.append(v ^ ((trace[y] & trace[mul[2][y]]) << 2))
    F, G, shear = [], [], []
    for Y in range(q*q):
        for X in range(q*q):
            b = f[X ^ Y] ^ f[X] ^ f[Y]
            F.append(b)
            G.append(b ^ f[X])
            shear.append(X | ((X ^ Y) << (2*k)))
    check(all(shear[shear[v]] == v for v in range(q**4)), "involution")
    return F, G, shear


def degree_and_walsh(table, k, name):
    n = 4*k
    size = 1 << n
    # Binary Moebius transform computes all ANF coefficients at once.
    anf = table.copy()
    for j in range(n):
        bit = 1 << j
        for i in range(size):
            if i & bit:
                anf[i] ^= anf[i ^ bit]
    coeffs = [(i.bit_count(), a) for i, a in enumerate(anf) if a]
    for mask in range(1, 1 << k):
        deg = max((d for d, a in coeffs if (a & mask).bit_count() & 1), default=0)
        check(deg == 2, (name, mask, "degree"))
        signs = [1 - 2*((a & mask).bit_count() & 1) for a in table]
        for j in range(n):
            bit = 1 << j
            for i in range(size):
                if i & bit:
                    a, b = signs[i ^ bit], signs[i]
                    signs[i ^ bit], signs[i] = a + b, a - b
        check(all(abs(w) == 1 << (2*k) for w in signs), (name, mask, "Walsh"))
    print(f"  {name}: all {(1 << k) - 1} components have degree 2 "
          f"and constant absolute Walsh value {1 << (2*k)}.")


def polar(table, u, v):
    return table[u ^ v] ^ table[u] ^ table[v] ^ table[0]


def planes(q):
    """Each 2-space in K^4 occurs once via its row-reduced echelon matrix."""
    for p, r in combinations(range(4), 2):
        free = [(i, j) for i, pivot in enumerate((p, r))
                for j in range(pivot + 1, 4) if j != r]
        rows = [[0]*4, [0]*4]
        rows[0][p] = rows[1][r] = 1
        for entries in product(range(q), repeat=len(free)):
            for (i, j), val in zip(free, entries):
                rows[i][j] = val
            yield rows


def verify(k):
    q = 1 << k
    mul, trace = field(k)
    F, G, shear = truth_tables(k, mul, trace)
    print(f"({4*k},{k}) over GF({q}), modulus a^{k} + a + 1")
    for table, name in ((F, "F"), (G, "G")):
        degree_and_walsh(table, k, name)

    # The polars are bilinear. Testing a binary basis suffices.
    basis = [1 << i for i in range(4*k)]
    vectors = range(q**4) if k == 3 else basis
    for w in vectors:
        cw = shear[w]
        for v in vectors:
            check(polar(G, v, w) == polar(F, v, cw), "incidence")
    which = "all input" if k == 3 else "all binary basis"
    print(f"  Polar identity verified on {which} pairs ({len(vectors)**2:,}).")

    # A common totally isotropic 2k-space D equals its perpendicular for
    # component 1. Since component 2 is b_2(v,w)=b_1(v,a*w), necessarily
    # a*D is contained in D, so D is K-linear. Verify this identity below.
    def scale(row, scalar):
        return sum(mul[scalar][x] << (k*j) for j, x in enumerate(row))

    for table in (F, G):
        for w in basis:
            coords = [(w >> (k*j)) % q for j in range(4)]
            aw = scale(coords, 2)
            for v in basis:
                check((polar(table, v, w) >> 1) & 1 == polar(table, v, aw) & 1,
                      "relative operator")

    count = [0, 0]
    total = 0
    for rows in planes(q):
        total += 1
        space = [scale(row, 1 << i) for row in rows for i in range(k)]
        for i, table in enumerate((F, G)):
            if all(polar(table, u, v) == 0 for u, v in combinations(space, 2)):
                count[i] += 1
    check(total == (q*q + 1)*(q*q + q + 1), "plane count")
    check(count == [3*q + 1, q + 1], ("isotropic counts", count))
    print(f"  Of {total:,} K-planes, common totally isotropic: "
          f"F = {count[0]}, G = {count[1]}.")


if __name__ == "__main__":
    verify(3)
    verify(4)
