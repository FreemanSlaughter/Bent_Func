"""Necessary restrictions for M=L+b at w=548 and u=384, H=0. NumPy 2."""
from itertools import combinations
from collections import Counter
import numpy as np


def bits(n):
    return (np.arange(1 << n) >> np.arange(n)[:, None]) & 1


def mon(x):
    return np.array([a*b for a, b in combinations(x, 2)])


def walsh(v):
    v = v.copy()
    k = 1
    while k < v.shape[-1]:
        t = v.reshape(-1, 2, k)
        first = t[:, 0].copy()
        t[:, 0] += t[:, 1]
        t[:, 1] = first-t[:, 1]
        k *= 2
    return v


e, y = bits(6), bits(4)
L = 1 ^ ((e.sum(0)//2) % 2)
S = np.isin(e.sum(0), [0, 5, 6]).astype(int)
R = L-2*S+4*(np.arange(64) == 63)
Q = np.isin(y.sum(0), [0, 3, 4]).astype(int)
A = (y.sum(0) == 0).astype(int)
assert sorted(abs(walsh(2*R))) == [0]*56+[32]*8
E = bits(15).T @ mon(e) % 2
lines = e.T @ e % 2


def mu_tests(b):
    M = L ^ b
    bound = [996, 1084][b]
    F = walsh((1-M)*(1-2*(S ^ E)))
    costs = ((1-M).sum()-abs(F))//2
    mu = costs.min(1)
    assert mu.min() == 1+2*b
    if not b: assert np.array_equal(np.flatnonzero(mu == 1), [0, 32767])
    assert min(mu[mu != mu.min()]) == 5
    gap = np.sort(costs[mu == mu.min()], axis=1)[:, 1]-mu.min()
    assert min(gap) >= [14, 6][b]
    if not b: assert (np.sort(costs[mu == 5], axis=1)[:, 1] >= 11).all()
    assert set(abs(F).flatten()) <= {2, 6, 10, 14, 18, 22, 26, 34}
    nu = ((3+4*M).sum()-abs(walsh((1-2*E)*(3+4*M))).max(1))//2
    totals = Counter()
    ids = np.arange(len(E))
    for j in np.where((nu > 0) & (10*nu+106*mu.min() <= bound))[0]:
        for i in ids[40*mu+66*mu[ids ^ j]+10*nu[j] <= bound]:
            k = i ^ j
            # On Q=0, minimize 4|F'|+3|D|+3|P0|+7|P1|.
            # The triangle inequality supplies the first 3|P0|.
            cost = 64*6
            for sign in (0, 1):
                a = E[j] ^ lines ^ sign
                z = ((6+M)*a).sum(1)
                cost = min(cost, z.min())
            assert 10*(cost+mu[i])+36*mu[k] > bound
            totals[int(mu[i]), int(mu[k]), int(nu[j])] += 1
    print('Nonzero polar profiles', b, sorted(totals.items()))
    # One remaining rank-one mixed comparison for b=0.
    if not b:
        words = (y.T @ y % 2)
        words = np.vstack([words, 1-words])
        words = words[((1-Q)*words).sum(1) == 4]
        assert len(words) == 15 and ((words*Q).sum(1) == 4).all()
        tags = np.zeros((64, 16), int)
        tags[:, Q == 1] = bits(6).T
        least = 10**6
        for slope in lines[1:]:
            # All choices of the four marked circuit points are equivalent.
            u = Q*(1-M[:, None])*(1-2*(S[:, None] ^ (slope[:, None]*words[0])))
            w = abs(walsh(((1-2*tags[:, None, :])*u).reshape(-1, 1024)))
            least = min(least, 64*216-4*np.maximum(0, w-16).sum(1).max())
        assert least > 32*(1044-970)
        print('Mixed minimum penalty', least)


if __name__ == "__main__":
  for b in (0, 1):
    mu_tests(b)
