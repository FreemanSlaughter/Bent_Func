"""Verify the parity-space dimensions for quadratic14.py, with Python 3.10+."""
from quadratic14 import F, rank
from itertools import combinations


def prod(tables):
    result = (1 << 16384) - 1
    for table in tables:
        result &= table
    return result


X = [sum(1 << i for i in range(16384) if i >> j & 1) for j in range(14)]
values = [F(i) for i in range(16384)]
Y = [sum(1 << i for i, v in enumerate(values) if v >> j & 1) for j in range(6)]
Z = [sum((1 << j) for j, (a, b) in enumerate(combinations(range(6), 2))
         if v >> a & 1 and v >> b & 1) for v in values]
for j in range(14):
    for i in range(16384):
        if i >> j & 1:
            Z[i] ^= Z[i ^ (1 << j)]
quartic = rank(v for i, v in enumerate(Z) if i.bit_count() == 4)
basis = [prod(c) for c in combinations(X, 3)]


def moment(x):
    return sum(((m & x).bit_count() % 2) << i for i, m in enumerate(basis))


rows = [moment(prod(a) & x) for a in combinations(Y, 5) for x in X]
stats = (quartic, rank(rows), rank(rows + [moment(prod(Y))]))
print("Quartic dimension, cubic rank, augmented rank", stats, flush=True)
if stats != (15, 70, 71):
    raise ArithmeticError(stats)
xx = [[prod(c) for c in combinations(X, r)] for r in range(7)]
full = rank(prod_set & x for k in range(5, -1, -1)
            for prod_set in map(prod, combinations(Y, k))
            for r in range(7-k) for x in xx[r])
print("Full homogeneous parity rank", full)
if full != 15969:
    raise ArithmeticError(full)
