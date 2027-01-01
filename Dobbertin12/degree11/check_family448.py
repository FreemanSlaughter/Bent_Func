"""Nonconstant restricted polar in family448.md. NumPy 2."""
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


def mask(a):
    return a.astype(np.uint32) @ (np.uint32(1) << np.arange(32, dtype=np.uint32))


def count(a):
    return np.bitwise_count(a).astype(np.int32)


b = bits(5)
g = bits(15).T @ monomials(Y) % 2
mu = (36-abs(walsh((1-2*(A ^ g))*(1-Q))).max(1))//2
off = (56-abs(walsh((1-2*g)*(1-A))).max(1))//2
weight = (64-abs(walsh(1-2*g)).max(1))//2
assert np.array_equal(np.where(mu == 1)[0], [0, 32767])
assert min(mu[1:-1]) == 5 and max(mu) <= 13 and min(off[1:]) >= 11
aff = mask(b.T @ b % 2)
aff = np.r_[aff, ~aff]
odd = 1-2*bits(16).T
odd = odd[(odd == -1).sum(1) % 2 == 1]


def costs(q, a, p0, p1):
    # Rows are polars P. F'=A+aff on the s=m section.
    # K=A+P+aff with opposite constants independent.
    out = []
    for r in (0, 1):
        f = a[r] ^ aff[:, None]
        k = count(f & ~q[r])
        d = f ^ a[r] ^ [p0, p1][r][:, None, None] ^ aff
        p = count((a[1-r] ^ [p1, p0][r][:, None, None] ^ aff) & ~q[1-r])
        p = np.minimum(p, count(~q[1-r])-p)
        out.append((6*count(d & ~(f & ~q[r])) + 7*k + 7*p).min(-1))
    return np.stack(out, 1)


def run(v):
    s = (Y.T @ Y[:, v]) % 2
    order = np.argsort(32*s + np.arange(64)//2)
    q, a = [mask(h[order].reshape(2, 32)) for h in (Q, A)]
    p0 = mask(g[:, order[:32]])
    p1 = mask(g[:, order[32:]])
    ids = np.flatnonzero(~np.isin(p0, aff))
    assert len(ids) == 32768-32
    dt = np.concatenate([costs(q, a, p0[i:i+256], p1[i:i+256])
                         for i in range(0, len(g), 256)])
    assert (dt[0, :, 0] == 7).all() and dt[0, :, 1:].min() >= 101
    for h in (2, 4, 6):
        low = dt[ids].min(-1)
        low = 56 + 24*off[ids] + (8-h)*low[:, 0] + h*low[:, 1]
        assert low.min() >= 804
        assert (weight[ids[low <= 932]] == 16).all()
    m = L ^ int((Q ^ s ^ L[:, None]).sum() != 528)
    u = Q*(1-(s ^ m[:, None]))*(1-2*(A ^ L[:, None]))
    assert abs(u).sum() == 232
    penalty = min(64*232-4*np.maximum(0, abs(walsh((a[:, :, None]*u)
                  .reshape(-1, 1024)))-16).sum(1).max()
                  for a in np.array_split(odd, 64))
    for theta in (E[0], 1-E[0]):
        h = int(m @ theta)
        best = np.full(32, 10000)
        for i in ids[weight[ids] == 16]:
            row = dt[theta*i, m]
            low = 24*off[i] + row.min(1).sum()
            if low > 932:
                continue
            # eta=0 on theta=0. A common slope on theta=1.
            u0 = row[np.arange(16)[:, None], theta[:, None]*np.arange(32)]
            u1 = row[np.arange(16)[:, None], theta[:, None]*np.arange(32)+32]
            result = 24*off[i] + np.minimum(u0, u1).sum(0)
            result += (1-(u1 < u0).sum(0) % 2)*abs(u1-u0).min(0)
            best = np.minimum(best, result)
        print('mask', v, 'overlap', h, 'zero / nonzero slope', best[0],
              best[1:].min(), 'even penalty', penalty)
        assert best[1:].min() > 932 and 32*best[0]+penalty > 31360


for v in (1, 3, 7):
    run(v)
