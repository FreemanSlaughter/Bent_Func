#!/usr/bin/env python3
"""A cubic (8,3)-bent function without a Boolean extension.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

All vectors use little-endian coordinates. Python 3.10+, no dependencies.
"""
from itertools import combinations

COLUMNS = [(1, 2, 4, 8), (6, 3, 12, 11), (5, 15, 7, 9)]
V = range(16)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def apply(columns, y):
    out = 0
    for i, col in enumerate(columns):
        if (y >> i) & 1:
            out ^= col
    return out


def dot(x, y):
    return (x & y).bit_count() % 2


def permute(y):
    # Decimal vectors are added by XOR. Products are ordinary bit products.
    a, b, c, d = ((y >> i) & 1 for i in range(4))
    return y ^ (9 * (b * (a ^ c))) ^ (2 * (d * (a ^ c))) ^ (6 * b * d)


def function(x, y):
    z = permute(y)
    val = sum(dot(x, apply(M, z)) << i for i, M in enumerate(COLUMNS))
    return val ^ int((y & 3) == 3)


def reduce_row(v, basis):
    while v.bit_length() in basis:
        v ^= basis[v.bit_length()]
    return v


def basis_of(rows):
    basis = {}
    for v in rows:
        v = reduce_row(v, basis)
        if v:
            basis[v.bit_length()] = v
    return basis


def monomials():
    # Each 256-bit row is a function on the inputs. The high three
    # coordinates of a graph point are F, the low eight are (x,y).
    graph = [x | (y << 4) | (function(x, y) << 8) for y in V for x in V]
    columns = [sum(((p >> j) & 1) << i for i, p in enumerate(graph))
               for j in range(11)]
    for degree in range(4):
        for indices in combinations(range(11), degree):
            if indices == (8, 9, 10):
                continue
            row = (1 << 256) - 1
            for i in indices:
                row &= columns[i]
            yield row


def affine_tests():
    # Applying this row to g tests
    # g(x,y) + g(0,y) = sum_{i in supp(x)} (g(e_i,y) + g(0,y)).
    for y in V:
        for x in V:
            if x.bit_count() < 2:
                continue
            row = (1 << x) ^ 1
            for i in range(4):
                if (x >> i) & 1:
                    row ^= (1 << (1 << i)) ^ 1
            yield row << (16 * y)


def slope_equations():
    # Variables are the four bits of rho(z), grouped in order z=0,...,15.
    for z, w in combinations(V, 2):
        images = [apply(M, z ^ w) for M in COLUMNS]
        normals = [a for a in range(1, 16) if all(dot(a, t) == 0 for t in images)]
        require(len(normals) == 1, "Expected a hyperplane")
        a = normals[0]
        yield (a << (4 * z)) ^ (a << (4 * w))


def main():
    require(len({permute(y) for y in V}) == 16,
            "The quadratic map must permute the field")
    for b in range(1, 8):
        values = {apply([apply(M, y) for M in COLUMNS], b) for y in V}
        require(len(values) == 16, "Singular component matrix")
    print("All 7 nonzero combinations of the matrices are invertible.")
    rows = list(monomials())
    basis = basis_of(rows)
    require((len(rows), len(basis)) == (231, 207), "Unexpected monomial rank")
    print("231 monomial rows have binary rank 207.")
    tests = list(affine_tests())
    require(len(tests) == 176 and all(reduce_row(v, basis) == 0 for v in tests),
            "An affine restriction test failed")
    print("The row span contains all 176 affine restriction tests.")
    equations = list(slope_equations())
    ranks = len(basis_of(equations)), len(basis_of(v | (1 << 64) for v in equations))
    require(len(equations) == 120 and ranks == (57, 58), "Unexpected slope ranks")
    print("120 equations on 64 slope bits have rank 57 and augmented rank 58.")
    edges = [(0,1), (0,3), (0,4), (0,8), (1,2), (1,4), (1,8),
             (2,3), (2,4), (2,8), (3,8)]
    normals = [8,15,3,4,15,5,2,8,6,1,7]
    system = dict(zip(combinations(V,2), equations, strict=True))
    total = 0
    for (z,w), a in zip(edges, normals, strict=True):
        require(system[z,w] == ((a << (4*z)) ^ (a << (4*w))), "Wrong normal")
        total ^= system[z,w]
    require(total == 0 and len(edges)%2 == 1, "Parity certificate failed")
    print("The eleven equations in the note sum to 0 = 1.")
    print("No Boolean extension exists.")


if __name__ == "__main__":
    main()
