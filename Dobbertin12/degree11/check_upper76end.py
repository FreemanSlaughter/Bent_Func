"""Linear checks for upper76end.md. Use Python 3.10+ with assertions."""
from itertools import combinations


def subsets(n, k):
    return [i for i in range(1 << n) if i.bit_count() == k]


def radical(form, n, k):
    """Relations among k-fold contractions."""
    pivots = {}
    for p in subsets(n, k):
        row = sum(1 << (x ^ p) for x in form if x & p == p)
        label = 1 << p
        while row and row.bit_length() in pivots:
            r, l = pivots[row.bit_length()]
            row ^= r
            label ^= l
        if row:
            pivots[row.bit_length()] = row, label
        else:
            yield [v for v in subsets(n, k) if label >> v & 1]


def rank(rows):
    pivots = {}
    for x in rows:
        while x and x.bit_length() in pivots:
            x ^= pivots[x.bit_length()]
        if x:
            pivots[x.bit_length()] = x
    return len(pivots)


def wedge(v, w):
    z = 0
    for a in v:
        for b in w:
            if not a & b:
                z ^= 1 << (a | b)
    return z


def form(s):
    return [sum(1 << "abcxyzefuv".index(x) for x in term)
            for term in s.split()]


def check(n, k, terms, i, j, shifts, extras=""):
    q = form(terms)
    left = list(radical(q, n, i))
    right = list(radical(q, n, j))
    tests = [wedge(v, w) for v in left for w in right]
    basis = [wedge([x], form(t)) for x in subsets(n, 1) for t in shifts]
    basis.extend(1 << x for x in form(extras))
    assert all((v & w).bit_count() % 2 == 0 for v in basis for w in tests)
    assert rank(tests) + rank(basis) == len(subsets(n, k))
    print(terms, "degree", k, "solution dimension", rank(basis))


for q in ("abc xyz xef", "xbc yac zab aef"):
    # C(Q) is obtained by annihilating singles times the pair kernel.
    # In this test use all singles instead of a contraction kernel.
    relations = list(radical(form(q), 8, 2))
    equations = [wedge([x], v) for x in subsets(8, 1) for v in relations]
    basis = [sum(1 << x for x in form(t)) for t in (q, "abc")]
    assert rank(basis) == 2 and rank(equations) == 56-2
    assert all((v & w).bit_count() % 2 == 0 for v in basis for w in equations)
    print(q, "centroid dimension", 2)
    check(8, 4, q, 2, 2, [q, "abc"])
p = "uxbc uyac uzab uaef vabc"
check(10, 5, p, 2, 3, [p], "abcyu abczu abceu abcfu")
