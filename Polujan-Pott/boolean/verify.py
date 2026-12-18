"""Check the nine quartic representatives in Boolean counterexamples to V.2.

Requires Python 3.10+ and NumPy. All polynomial computations are binary and
all Walsh calculations are on signed 32-bit integers.
"""
from itertools import combinations, product

import numpy as np


def require(test, label):
    if not test:
        raise AssertionError(label)


def subsets(s):
    """All submasks of s, including 0 and s."""
    original = s
    while s:
        yield s
        s = (s - 1) & original
    yield 0


def partitions(s):
    """One block contains the lowest element; recurse on its complement."""
    if not s:
        yield ()
        return
    lo = s & -s
    for rest in subsets(s ^ lo):
        first = rest | lo
        for others in partitions(s ^ first):
            yield (first, *others)


def representative(k, case):
    # Use bit 2^(S-1) for z_S, and the 2k remaining bits for u and v.
    poly = {sum(1 << (s-1) for s in pi) for pi in partitions(15) if len(pi) > 1}
    require(len(poly) == 14, "number of nontrivial partitions")
    u = [1 << (14+i) for i in range(k)]
    v = [p << k for p in u]
    poly.update(a | b for a, b in zip(u, v))
    if case == "volume":
        poly.add(sum(u))
    else:
        for i, (a, b) in enumerate(list(combinations(u, 2))[:int(case)]):
            poly.add((1 << ((1 << i)-1)) | a | b)
    return 14+2*k, poly


def walsh(n, poly):
    # All variable masks are bit positions, in increasing order.
    values = np.zeros(1 << n, dtype=np.int32)
    values[list(poly)] = 1
    for i in range(n):
        h = 1 << i
        block = values.reshape(-1, 2*h)
        block[:, h:] ^= block[:, :h]
    values = 1 - 2 * values
    for i in range(n):
        h = 1 << i
        block = values.reshape(-1, 2*h)
        left, right = block[:, :h], block[:, h:]
        a = left.copy()
        left[:] = a + right
        right[:] = a - right
    require(np.all(np.abs(values) == 1 << (n//2)), "Walsh magnitudes")
    return abs(int(values[0]))


def derivatives(poly):
    # Delta_I f is the sum of x^(S-I) over S containing I.
    rows = {}
    for s in poly:
        for i in subsets(s):
            rows.setdefault(i, set()).add(s ^ i)
    return rows


def eliminate(rows):
    """Return independent row indices and relations among the input rows."""
    pivots = {}
    independent = []
    relations = []
    for i, row in rows.items():
        v, label = set(row), {i}
        while v:
            p = max(v)
            if p not in pivots:
                pivots[p] = (v, label)
                independent.append(i)
                break
            w, tags = pivots[p]
            v ^= w
            label ^= tags
        else:
            relations.append(label)
    return independent, relations


def rank(polys):
    return len(eliminate(dict(enumerate(polys)))[0])


def signatures(poly):
    deriv = derivatives(poly)
    degree = max(s.bit_count() for s in poly)
    independent, _ = eliminate(deriv)
    basis = {i: deriv[i] for i in independent}

    # J=Ann(m^3) consists exactly of those a whose a f has degree <=2.
    _, j_basis = eliminate({i: {s for s in row if s.bit_count() >= 3}
                           for i, row in basis.items()})
    j2 = []
    for a, b in combinations(j_basis, 2):
        row = set()
        for i, j in product(a, b):
            if not i & j:
                row ^= deriv.get(i | j, set())
        j2.append(row)
    high = [row for i, row in deriv.items() if i.bit_count() >= degree-1]
    return (len(basis), rank(j2 + [{0}]) - 1, rank(high + j2) - rank(high))


if __name__ == "__main__":
    print(" n  k  case    Walsh  rank  r  outside")
    for k in range(4):
        cases = list(range(1+k*(k-1)//2))
        if k == 3:
            cases.append("volume")
        for case in cases:
            n, poly = representative(k, case)
            require(max(s.bit_count() for s in poly) == 4, "degree")
            magnitude = walsh(n, poly)
            size, r, outside = signatures(poly)
            print(f"{n:2}  {k}  {str(case):6}  {magnitude:4}   {size:2}   {r}     {outside}")
            target = (3, 3) if case == "volume" else (case, 0)
            require(size == n+2 and (r, outside) == target, "algebra invariants")
