"""Small exact checks of the binary ranks in quadratic-slices.md."""
from itertools import combinations

def rank(rows):
    basis = {}
    for v in rows:
        while v:
            p = v.bit_length()
            if p not in basis:
                basis[p] = v
                break
            v ^= basis[p]
    return len(basis)

def matrix(dim, order):
    # The moment of a squarefree monomial of degree 2*order is
    # one just when its variables are a union of symplectic pairs.
    terms = [frozenset(x) for x in combinations(range(dim), order)]
    def gram(x, y):
        return not (x & y) and all((i ^ 1) in (x | y) for i in x | y)
    return [sum(int(gram(x, y)) << j for j, y in enumerate(terms)) for x in terms]

def check():
    for dim, order, expected in [(6, 1, 6), (8, 2, 28), (10, 2, 44)]:
        r = rank(matrix(dim, order))
        assert r == expected
        h = dim + 1 if order == 2 else 1
        print('Dimension', dim, 'rank', r, 'length bound', r + 2*h)

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Remove -O')
    check()
