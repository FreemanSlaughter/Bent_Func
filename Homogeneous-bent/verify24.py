"""Verify an explicit homogeneous quintic (48,24) bent map in Python 3.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

v24.txt lists hexadecimal coefficient vectors of quintic monomials in
ascending order of 24-bit masks. The least significant bit denotes index 0.
The gradient matrix for output component j is multiplication by X^j in
F_2[X] modulo P, with columns indexed by ascending powers of X.
"""
from itertools import combinations
from pathlib import Path

N, V, P = 24, 8837338, 0x100001b

def check(ok):
    if not ok:
        raise ArithmeticError("invalid certificate")

def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a

def gcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return a

def check_irreducible():
    # Rabin's test. The prime divisors of N are 2 and 3.
    x = 2
    for i in range(1, N + 1):
        square = sum(((x >> j) & 1) << (2*j) for j in range(N))
        x = rem(square, P)
        if i in (8, 12):
            check(gcd(x ^ 2, P) == 1)
    check(x == 2)

def verify():
    check_irreducible()
    coefficients = [int(w, 16) for w in Path(__file__).with_name("v24.txt").read_text().split()]
    edges = sorted(sum(e) for e in combinations([1 << i for i in range(N)], 5))
    check(len(edges) == len(coefficients) == 42504)
    check(all(0 <= c < (1 << N) for c in coefficients))
    for i in range(N):
        # Compute every contraction of order 2, 3, 4 and 5 at S^i V.
        v = ((V << i) | (V >> (N - i))) & ((1 << N) - 1)
        values = {}
        for a, c in zip(edges, coefficients):
            u = a & v
            b = u
            while b:
                if b & (b-1):
                    values[a ^ b] = values.get(a ^ b, 0) ^ c
                b = (b-1) & u
        # Gradient column i has component j equal to X^(i+j) mod P.
        expected = {}
        for j in range(N):
            g = rem(1 << (i+j), P)
            for k in range(N):
                if (g >> k) & 1:
                    expected[1 << k] = expected.get(1 << k, 0) ^ (1 << j)
            # The degree-five contraction equals v dotted with the gradient.
            if bin(g & v).count("1") % 2:
                expected[0] = expected.get(0, 0) ^ (1 << j)
        check({a:c for a, c in values.items() if c} == expected)
    print("Verified all 24 gradient matrices, contractions and field irreducibility.")

if __name__ == "__main__":
    verify()
