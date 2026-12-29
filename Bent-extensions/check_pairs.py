#!/usr/bin/env python3
"""Finite cases in the quadratic two-output extension theorem.

Matrices are lists of binary columns. Bit 0 is the top row. A polynomial
is encoded with its coefficient of X**i in bit i. No dependencies.
"""
from itertools import product


def irreducibles(d):
    """Trial division by every monic divisor of degree at most d/2."""
    for p in range(1 << d, 2 << d):
        for h in range(2, 2 << (d // 2)):
            r = p
            while r.bit_length() >= h.bit_length():
                r ^= h << (r.bit_length() - h.bit_length())
            if not r:
                break
        else:
            yield p


def companion(p):
    d = p.bit_length() - 1
    return [2 << i for i in range(d - 1)] + [p ^ (1 << d)]


def repeated(links):
    C = []
    for i, bit in enumerate((*links, 0)):
        C.extend([2 << (2*i), (3 + 4*bit) << (2*i)])
    return C


def nonsingular(columns):
    sums = {0}
    for v in columns:
        if v in sums:
            return False
        sums |= {x ^ v for x in sums}
    return True


def verify(C, D):
    if len(C) != len(D) or any(x < 0 or x >= (1 << len(C)) for x in C + D):
        raise ValueError((C, D))
    for a, b, c in product(range(2), repeat=3):
        if a or b or c:
            cols = [(a << i) ^ (b * u) ^ (c * v)
                    for i, (u, v) in enumerate(zip(C, D))]
            if not nonsingular(cols):
                raise ValueError((C, D, a, b, c))


def main():
    for r, D in [(2, [6, 12, 11, 2]), (3, [6, 47, 7, 56, 52, 33])]:
        for links in product(range(2), repeat=r-1):
            verify(repeated(links), D)
        print(f'{r} quadratic blocks: all {1 << (r-1)} link patterns pass')
    for d, D in [(3, [27, 28, 1, 30, 8]),
                 (4, [32, 6, 24, 26, 31, 53]),
                 (5, [89, 55, 102, 98, 112, 82, 121])]:
        polys = list(irreducibles(d))
        for p in polys:
            verify(companion(7) + [v << 2 for v in companion(p)], D)
        print(f'Quadratic plus degree {d}: pass for {polys}')


if __name__ == '__main__':
    main()
