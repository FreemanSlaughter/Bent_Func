"""Exact checks for the note on Nagy's Problem 1. Python 3.10+, standard library."""
from fractions import Fraction
from itertools import combinations, permutations, product
from math import comb


def require(test, label):
    if not test:
        raise AssertionError(label)


def bernstein():
    # Expand the polynomial directly, storing monomials by their exponent triples.
    poly = {}

    def term(coeff, i, j, k):
        powers = (i, j, k)
        poly[powers] = poly.get(powers, 0) + coeff

    term(-72, 1, 1, 1)
    for i in range(3):
        term(24, *(2 if j == i else 1 for j in range(3)))
        for power, c in [(4, -1), (2, 2), (0, -1)]:
            term(c, *(power if j == i else 0 for j in range(3)))
    for e in product((0, 2), repeat=3):
        term(-9 * (-1)**e.count(0), *e)
    for i, j, k in permutations(range(3)):
        for a, ca in [(2, 1), (0, -1)]:
            for b, cb in [(1, -1), (2, 4), (3, -1)]:
                powers = [0, 0, 0]
                powers[i], powers[j] = a, b
                term(-3 * ca * cb, *powers)

    # Extract [u^k] (a+bu)^j (10+10u)^(4-j), normalized by 10^4 binom(4,k).
    rows = []
    for a, b in [(0, 5), (5, 10), (10, 16)]:
        for k in range(5):
            row = []
            for j in range(5):
                c = sum(comb(j, t) * a**(j-t) * b**t * comb(4-j, k-t)
                        for t in range(min(j, k)+1))
                row.append(Fraction(c, 10**j * comb(4, k)))
            rows.append(row)

    def coefficient(x, y, z):
        return sum(c * x[i] * y[j] * z[k] for (i, j, k), c in poly.items())

    vals = [coefficient(*r) for r in product(rows, repeat=3)]
    require(len(vals) == 3375 and min(vals) >= 0, "polynomial certificate")
    print(f"Bernstein coefficients: {len(vals)}, minimum {min(vals)}, zeros {vals.count(0)}")


def mul(a, b):
    """GF(64) with polynomial T^6 + T + 1, low degree in low bits."""
    r = 0
    while b:
        if b & 1:
            r ^= a
        a <<= 1
        if a >= 64:
            a ^= 0b1000011
        b >>= 1
    return r


def graph(x):
    s = mul(x, x)
    return x | (mul(s, x) << 6) | (mul(mul(s, s), x) << 12)


def six_bits():
    # Distinct sums of triples exclude vanishing sets of size four or six.
    v = [graph(x) for x in range(64)]
    sums = {a ^ b ^ c for a, b, c in combinations(v, 3)}
    require(len(sums) == comb(64, 3), "triple-sum uniqueness")
    print(f"Distinct graph triple sums: {len(sums)} of {comb(64, 3)}")

    # Interpolate through zero and the six listed basis vectors.
    basis = [1, 2, 4, 18, 26, 49]
    span = {0}
    for i in basis:
        span |= {p ^ v[i] for p in span}
    require(len(span) == len({p & 63 for p in span}) == 64, "graph of a linear map")
    hit = [i for i in range(64) if v[i] in span]
    require(hit == [0, *basis, 62], "agreement witness")
    print(f"Linear witness matches at {hit}. Distance = {64-len(hit)}.")


def three_outputs():
    masks = range(1, 8)
    counts = {}
    for k in range(8):
        for s in combinations(masks, k):
            v = 0
            for a in s:
                v ^= a
            if v == 0:
                counts[k] = counts.get(k, 0) + 1
    require(counts == {0: 1, 3: 7, 4: 7, 7: 1}, "zero-sum subsets")
    print("Zero-sum subsets of the seven masks by size:", counts)


if __name__ == "__main__":
    bernstein()
    six_bits()
    three_outputs()
