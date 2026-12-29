"""Exclude fixed cubic parts of extensions of quadratic14.F.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Python 3.10+ standard library. No solver or random sampling is used.
"""
from functools import lru_cache, reduce
from itertools import combinations
from operator import and_
from quadratic14 import F, mul

V = range(1 << 14)


def check(ok):
    if not ok:
        raise ArithmeticError("orbit check failed")


def transform(v):
    # The inverse of 2 in the field is 5.
    return (v & 12288) | sum(mul((v >> i) & 7, 2 if i < 6 else 5) << i
                             for i in range(0, 12, 3))


def indices(v):
    """Positions of set bits, numbered from zero."""
    while v:
        yield (v & -v).bit_length() - 1
        v &= v - 1


def coordinates(table, n):
    return [sum(1 << i for i, v in enumerate(table) if (v >> j) & 1)
            for j in range(n)]


def products(X, k):
    return [reduce(and_, c) for c in combinations(X, k)]


def moment(m, basis):
    return sum(((m & x).bit_count() & 1) << i for i, x in enumerate(basis))


def combination(mask, basis):
    x = 0
    for i in indices(mask):
        x ^= basis[i]
    return x


def span(rows):
    b = {}
    for x in rows:
        while x and x.bit_length()-1 in b:
            x ^= b[x.bit_length()-1]
        if x:
            b[x.bit_length()-1] = x
    return b


def remainder(x, b):
    r = 0
    while x:
        i = x.bit_length()-1
        if i in b:
            x ^= b[i]
        else:
            r |= 1 << i
            x ^= 1 << i
    return r


def affine_solutions(rows, n):
    """Return one particular solution and a kernel basis. Bit 0 is the RHS."""
    b = span(rows)
    if 0 in b:
        return None

    def back(v):
        for i in sorted(b):
            if (v & b[i]).bit_count() & 1:
                v |= 1 << i
        return v >> 1

    return back(1), [back(1 << i) for i in range(1, n+1) if i not in b]


def invariant_cubics(X, Y):
    T = products(X, 3)
    shifted = products(coordinates([transform(i) for i in V], 14), 3)
    diff = [x ^ y for x,y in zip(T, shifted)]
    # The ANF coefficient indexed by m sums all values indexed by subsets of m.
    rows = []
    for m in V:
        if m.bit_count() == 3:
            sub = m
            mask = 1
            while sub:
                mask |= 1 << sub
                sub = (sub-1) & m
            rows.append(moment(mask, diff) << 1)
    dimension = len(T)-len(span(rows))
    print("Invariant cubic dimension:", dimension)
    check(dimension == 52)
    rows.extend(moment(x & y, T) << 1 for x in X for y in products(Y, 5))
    rows.append((moment(reduce(and_, Y), T) << 1) | 1)
    a, free = affine_solutions(rows, len(T))
    print("Free coefficients after parity:", len(free))
    check(len(free) == 41)
    return [combination(u, T) for u in [a]+free]


def quad_row(m, W):
    # Binary polynomial wt(m * (W[0]+sum t_i W[i]))/2 modulo two.
    terms = [x & m for x in W]
    check(all(t.bit_count() % 2 == 0 for t in terms))
    # Pair products involving W[0] contribute to the linear coefficients.
    linear = sum((t.bit_count() >> 1 & 1) << i for i,t in enumerate(terms))
    pairs = sum(((x & y).bit_count() & 1) << i
                for i,(x,y) in enumerate(combinations(terms,2),1))
    return linear ^ pairs


def linear_solver(c, columns):
    # Eliminate the vector-valued affine equation c + sum t_i columns[i] = 0.
    basis = {}
    dep = []
    for j,x in enumerate(columns):
        t = 1 << j
        while x and x.bit_length() in basis:
            v,s = basis[x.bit_length()]
            x ^= v
            t ^= s
        if x:
            basis[x.bit_length()] = x,t
        else:
            dep.append(t)
    a = 0
    while c:
        if c.bit_length() not in basis:
            return None
        v,s = basis[c.bit_length()]
        c ^= v
        a ^= s
    return a,dep


def quadratic_solutions(equations, n, split):
    # Pack all equations in columns of coefficients, one bit per equation.
    def column(i):
        return sum(((r >> i) & 1) << j for j,r in enumerate(equations))
    linear = [column(i) for i in range(n+1)]
    quadratic = {p:column(i) for i,p in enumerate(combinations(range(n),2),n+1)}

    def evaluate(t):
        return (linear[0] ^ combination(t, linear[1:]) ^
                reduce(int.__xor__, (quadratic[p] for p in combinations(indices(t),2)), 0))

    @lru_cache(None)
    def project(k):
        # Eliminate all monomials with two as yet unassigned variables.
        b = span(v for (i,j),v in quadratic.items() if i >= k)
        return ([remainder(v,b) for v in linear],
                {pair:remainder(v,b) for pair,v in quadratic.items()})

    def visit(k, prefix):
        L,B = project(k)
        c = L[0] ^ combination(prefix,L[1:])
        for pair in combinations(indices(prefix),2):
            c ^= B[pair]
        columns = L[k+1:]
        for i in indices(prefix):
            for j in range(k,n):
                columns[j-k] ^= B[i,j]
        result = linear_solver(c,columns)
        if result is None:
            return
        a,dep = result
        if len(dep) > 10:
            d = min(7,n-k)
            for t in range(1 << d):
                yield from visit(k+d, prefix | (t << k))
        else:
            for j in range(1 << len(dep)):
                t = prefix | ((a ^ combination(j,dep)) << k)
                if evaluate(t) == 0:
                    yield t

    for prefix in range(1 << split):
        yield from visit(split,prefix)


def main():
    table = [F(i) for i in V]
    check(all(table[transform(i)] == mul(2,z & 7) + 8*mul(2,z >> 3)
              for i,z in enumerate(table)))
    X,Y = coordinates(V,14), coordinates(table,6)
    W = invariant_cubics(X,Y)
    M = [x & y for y in products(Y,3) for x in products(X,2)]
    equations = list(span(quad_row(m,W) for m in M).values())
    print("Independent coefficient rows for the first mod-4 test:", len(equations))
    check(len(equations)==248)
    solutions = sorted(quadratic_solutions(equations,len(W)-1,13))
    print("Cubic parts surviving the first mod-4 test:", len(solutions))
    check(len(solutions)==9 and len(set(solutions))==9)
    Q = products(X,2)
    for t in solutions:
        v = W[0] ^ combination(t,W[1:])
        check(all((v & m).bit_count()%4 == 0 for m in M))
        # Second mod-4 test is affine in the 91 lower quadratic coefficients.
        tests = [v & y & x for y in products(Y,4) for x in X]
        check(all(z.bit_count()%2 == 0 for z in tests))
        rows = [(moment(z,Q)<<1) | ((z.bit_count()>>1)&1) for z in tests]
        check(affine_solutions(rows,len(Q)) is None)
    print("All nine lower-term systems are inconsistent.")


if __name__ == '__main__':
    main()
