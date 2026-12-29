#!/usr/bin/env python3
"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

Verify a quadratic (14,6)-bent map having no quadratic extension.
See reduction.py and quartic_check.py for restrictions on higher degrees.
"""
from collections import Counter


def mul(u, v):
    """Product in GF(8), with bit i encoding z^i and z^3=z+1."""
    w = 0
    while v:
        if v & 1:
            w ^= u
        u <<= 1
        if u & 8:
            u ^= 11
        v >>= 1
    return w


def sq(u):
    return mul(u, u)


def F(i):
    """Pack a,b in GF(8) as a + 8*b, with a,b integers 0..7."""
    x = [i & 7, (i >> 3) & 7]
    y = [(i >> 6) & 7, (i >> 9) & 7]
    t, u = (i >> 12) & 1, (i >> 13) & 1
    terms = [sq(sq(mul(*x)))]
    terms += [mul(sq(a), b) for a in x for b in y]
    terms += [sq(mul(a, sq(b))) for a in y for b in y]
    terms += [t * x[0], t * x[1], u * x[0], u * x[1]]
    coefficients = [1, 2, 30, 19, 6, 34, 43, 7, 1, 1, 8, 15, 5]
    result = 0
    for c, a in zip(coefficients, terms, strict=True):
        result ^= mul(c & 7, a) + 8 * mul(c >> 3, a)
    return result


def anf_degree(table):
    coeff = table[:]
    for j in range(14):
        bit = 1 << j
        for i in range(1 << 14):
            if i & bit:
                coeff[i] ^= coeff[i ^ bit]
    return max(i.bit_count() for i, c in enumerate(coeff) if c)


def rank(rows):
    pivots = {}
    for r in rows:
        while r and r.bit_length() in pivots:
            r ^= pivots[r.bit_length()]
        if r:
            pivots[r.bit_length()] = r
    return len(pivots)


def main():
    values = [F(i) for i in range(1 << 14)]
    degree = anf_degree(values)
    basis = [1 << j for j in range(14)]
    B = [[values[p ^ q] ^ values[p] ^ values[q] ^ values[0]
          for q in basis] for p in basis]
    ranks = Counter(rank([sum(((v & a).bit_count() % 2) << j
                              for j, v in enumerate(row)) for row in B])
                    for a in range(1, 64))
    fiber = [int(z == 63) for z in values]
    fiber_degree = anf_degree(fiber)
    if (degree, ranks, sum(fiber), fiber_degree) != (2, {14: 63}, 238, 11):
        raise ArithmeticError((degree, ranks, sum(fiber), fiber_degree))
    print("Vectorial algebraic degree", degree)
    print("Polar rank distribution", dict(ranks))
    print("Fiber over 63 has size", sum(fiber), "and indicator degree", fiber_degree)
    print("No Boolean function of degree at most two extends F.")


if __name__ == "__main__":
    main()
