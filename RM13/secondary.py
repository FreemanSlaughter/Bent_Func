"""Binary rank computations for the ten-dimensional core.

Exterior monomials use masks on 10 bits. An element of the exterior
algebra is an integer whose set bits are the masks of its monomials.
"""
from itertools import combinations
from fractions import Fraction

N = 10
FULL = (1 << N) - 1
PAIRS = [3 << j for j in range(0, N, 2)]


def divided(d):
    return sum(1 << sum(t) for t in combinations(PAIRS, d))


def terms(value):
    while value:
        m = value.bit_length() - 1
        yield m
        value ^= 1 << m


def multiply(u, v):
    out = 0
    for a in terms(u):
        for b in terms(v):
            if not a & b:
                out ^= 1 << (a | b)
    return out


def elimination(columns):
    pivots = {}
    relations = []
    for source, target in columns:
        while target:
            index = target.bit_length()
            if index not in pivots:
                pivots[index] = source, target
                break
            u, v = pivots[index]
            source ^= u
            target ^= v
        if not target:
            relations.append(source)
    return len(pivots), relations


def degree_map(d, j):
    D = divided(d)
    monomials = (1 << sum(1 << i for i in s) for s in combinations(range(N), j))
    return elimination((u, multiply(u, D)) for u in monomials)


def pairing_rank(left, right, R):
    # The coefficient of the top monomial in u * R * v.
    columns = []
    for u in left:
        dual = sum(1 << (FULL ^ m) for m in terms(multiply(u, R)))
        column = sum(1 << i for i, v in enumerate(right) if (dual & v).bit_count() % 2)
        columns.append((0, column))
    return elimination(columns)[0]


def check():
    Q = divided(1)
    d2 = divided(2)
    for d in [2, 3]:
        ranks = [degree_map(d, j)[0] for j in range(N - 2*d + 1)]
        print('d', d, 'leading ranks', ranks, 'sum', sum(ranks))
        assert sum(ranks) == {2: 232, 3: 66}[d]
        j = 6-d
        K = degree_map(d, j)[1]
        T = degree_map(d, j+1)[1]
        L = multiply(divided(d-2), 1 << 1)  # x1 or Q x1
        B = multiply(divided(d-2), 1 << 5)  # x1 x3 or Q x1 x3
        result = (len(K), len(T), pairing_rank(K, T, L), pairing_rank(K, K, B))
        print('dimensions and pairing ranks', result)
        assert result == {2: (165, 242, 116, 68), 3: (110, 209, 74, 40)}[d]
        if d == 2:
            assert pairing_rank(K, K, Q) == 164
            print('Q pairing rank', 164)
        else:
            # Optional check that adding D2 to Q x1 x3 retains rank at least 40.
            assert pairing_rank(K, K, B ^ d2) >= 40

    budget = (81*4096 - 92*1984) // 88
    base = 4*(232 + 2*66)
    print('budget', budget, 'base', base, 'extra room', budget - base)
    assert budget == 1696 and base == 1456
    assert min(2*(116 + 2*74), 2*(68 + 2*40), 2*164) > budget - base
    lower_bias = 1 - 2*Fraction(budget - 2*4*66, 4096)
    slack = Fraction(88*(budget - base), 4096)
    print('lower bias', lower_bias, 'slack', slack)
    assert lower_bias == Fraction(55, 128)
    assert max(Fraction(1, 4), Fraction(128-46, 256), Fraction(512-232, 1024)) < lower_bias
    assert slack == Fraction(165, 32)
    assert 21 - slack/2 > 16


if __name__ == '__main__':
    check()
