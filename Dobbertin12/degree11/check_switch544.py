"""Integer checks for the switched six-bit sections at rank ten and weight 544."""
from itertools import combinations
from collections import Counter
import numpy as np


def walsh(a):
    a = a.copy()
    k = 1
    while k < a.shape[-1]:
        u = a.reshape(-1, 2, k)
        x, y = u[:, 0].copy(), u[:, 1].copy()
        u[:, 0], u[:, 1] = x + y, x - y
        k *= 2
    return a


def bits(n):
    return np.array([[x >> i & 1 for x in range(1 << n)] for i in range(n)])


def symmetric(U, d):
    return sum(np.prod(c, axis=0) for c in combinations(U, d)) % 2


def monomials(U):
    return np.array([x*y for x,y in combinations(U, 2)])


E, Y = bits(4), bits(6)
L = 1 ^ symmetric(E, 1) ^ symmetric(E, 2)
vol = np.prod(E, axis=0)
A = np.isin(Y.sum(axis=0), [0, 5, 6]).astype(int)
h = (Y.sum(axis=0)+1)//2
Q = h % 2
assert Q.sum() == 28 and L.sum() == 6
X = np.vstack([np.repeat(E, 64, axis=1), np.tile(Y, 16) ^ np.repeat(E.sum(axis=0)%2, 64)])
B = (1 ^ symmetric(X, 3) ^ symmetric(X, 4)).reshape(16,64)
assert np.array_equal(B, A ^ L[:, None]*Q ^ vol[:, None])
for z in [0, 1]:
    Z = 2*h-3-2*(-1)**z*(L-2*vol)[:, None]
    J = B ^ z*L[:, None]
    r = 1-2*(Q ^ L[:, None])
    assert np.all((r*Z - 1 - 4*J) % 8 == 0)
    assert np.all((r*Z)[J == 0] == 1)
quad = (bits(11).T @ np.vstack([np.ones(16, dtype=int), E, monomials(E)])) % 2
assert len(quad[quad[:, L == 0].sum(axis=1) == 0]) == 2
assert min((quad[:32]^L).sum(axis=1)) == 6
print('Section model and quadratic words on L verified')

# All 2^15 choices of the quadratic part, then all slopes and both constants.
polars = monomials(Y)
hist, best = Counter(), []
for block in np.array_split(bits(15).T, 64):
    f = A ^ ((block @ polars) % 2)
    w = walsh((1-2*f)*Q)
    costs = (28-abs(w))//2
    for i, row in enumerate(costs):
        m = int(row.min())
        hist[m] += 1
        if m == 3:
            assert sorted(row)[1] >= 9
            j = row.argmin()
            best.append(f[i] ^ ((Y[:, j] @ Y) % 2) ^ int(w[i, j] < 0))
assert min(hist) == 3 and len(best) == 112 and hist[5] == 3024
print('Section minima', sorted(hist.items()))
best = np.array(best)
# k = -1 means no exceptional label, k = 0,1 tests the two types.
results = []
for k in [-1, 0, 1]:
    low = 10**9
    for v in ((Y.T @ Y) % 2)[1:]:
        m = L ^ int((Q^v).sum() > 32)
        M = m[:, None]^v
        assert (1^Q^M).sum() == 528
        U = (1-Q)*(1-M)*(1-2*L[:, None])
        if k >= 0:
            U[np.flatnonzero(L == k)[0]] *= -1
        F = walsh((U*(1-2*best[:, None, :])).reshape(len(best), -1))
        penalty = 64*296-4*np.maximum(0,abs(F)-16).sum(axis=1)
        low = min(low, int(penalty.min()))
    results.append(low)
assert min(results) == 7152
print('Minimum even penalties, no flip and one flip on each level', results)
