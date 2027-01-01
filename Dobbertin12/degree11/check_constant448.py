"""Integer check for the constant nonzero restricted polar at u=448."""
from itertools import combinations
import numpy as np


def bits(n):
    return (np.arange(1 << n)[None, :] >> np.arange(n)[:, None]) & 1


e, y, b = bits(4), bits(6), bits(5)
L = np.isin(e.sum(0), [0, 3, 4]).astype(int)
A = np.isin(y.sum(0), [0, 5, 6]).astype(int)
Q = ((y.sum(0)+1)//2) % 2
G = (bits(10).T @ np.array([x*y for x, y in combinations(b, 2)])) % 2
aff = (b.T @ b) % 2
aff = np.vstack([aff, 1 ^ aff])
words = G[:, None, :] ^ aff
rank2 = np.where(words.sum(2).min(1) == 8)[0]
assert len(rank2) == 155

for s, target in zip([y[0], y[0] ^ y[1], y[0] ^ y[1] ^ y[2]], [76, 76, 108]):
    m = L ^ int((L[:, None] ^ s ^ Q).sum() != 528)
    assert (m[:, None] ^ s ^ Q).sum() == 528
    order = np.argsort(32*s + np.arange(64)//2)
    a = A[order].reshape(2, 32)
    domain = 1-Q[order].reshape(2, 32)
    costs = np.array([((words ^ a[j])*domain[j]).sum(2).min(1) for j in range(2)])
    k = np.bincount(m) @ costs
    bmin = np.bincount(m) @ costs[::-1]
    minimum = (k + 7*bmin[rank2[:, None] ^ np.arange(1024)]).min()
    print("v hits", s @ A, "minimum", minimum)
    assert minimum == target
