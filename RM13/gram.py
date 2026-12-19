"""Check the support ranks in high_rank.md by binary elimination."""
from itertools import combinations
from fractions import Fraction


def rank(pairs, degree, j):
    # Bitmask of each monomial in D_degree.
    factors = [3 << (2*i) for i in range(pairs)]
    top = [sum(c) for c in combinations(factors, degree)]
    pivots = {}
    for subset in combinations(range(2*pairs), j):
        monomial = sum(1 << i for i in subset)
        # Index each output coordinate by its squarefree monomial mask.
        column = sum(1 << (monomial | v) for v in top if not monomial & v)
        while column:
            index = column.bit_length()
            if index not in pivots:
                pivots[index] = column
                break
            column ^= pivots[index]
    return len(pivots)


def support_bound(pairs, degree):
    ranks = [rank(pairs, degree, j) for j in range(2*(pairs-degree)+1)]
    print('pairs', pairs, 'degree', 2*degree, 'ranks', ranks, 'sum', sum(ranks))
    return sum(ranks)


if __name__ == '__main__':
    epsilon = support_bound(6, 3)
    quartic = [support_bound(m, 2) for m in range(3, 7)]
    assert quartic == [8, 46, 232, 1092]
    gamma = quartic[-1]
    assert (epsilon, gamma) == (364, 1092)
    deficit = Fraction(92*2016 + 176*epsilon + 88*gamma, 4096)
    print('deficit at least', deficit)
    assert deficit > 81
