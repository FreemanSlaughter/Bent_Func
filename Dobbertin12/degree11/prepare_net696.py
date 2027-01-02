"""Construct and verify the affine changes for the four-pair model in net696.md."""
import numpy as np

from check_680 import check_rank, write_screen, phase

assert __debug__
X = np.arange(2048)
L = [1, 2, 4, 7]


def par(t):
    return np.bitwise_count(t).astype(int) % 2


T = sum(par(X & mask) * (X >> (3+2*i) & X >> (4+2*i) & 1)
        for i, mask in enumerate(L)) % 2
assert T.sum() == 696 and abs(phase.wh(1-2*T)[1:]).max() == 240
check_rank(T, 8)
terms = phase.anf(T)
I = [1 << i for i in range(11)]
syms = []


def add(f):
    y = sum(par(X & m) << i for i, m in enumerate(f))
    assert len(set(y)) == 2048 and any(np.array_equal(T[y ^ i], T) for i in X)
    syms.append(f)


for i, mask in enumerate(L):
    j = 3 + 2*i
    for h in (j, j+1):
        P = I.copy()
        P[h] ^= mask
        add(P)
        P = I.copy()
        P[h] ^= I[2*j+1-h]
        add(P)
    if i < 3:
        P = I.copy()
        V = L.copy()
        V[i], V[i+1] = V[i+1], V[i]
        P[:3] = V[:3]
        P[j:j+4] = P[j+2:j+4] + P[j:j+2]
        add(P)
with open('genn.in', 'w') as f:
    print(11, len(terms), *terms, file=f)
    print(len(syms), file=f)
    for s in syms:
        print(*s, file=f)
    print(0, file=f)
with open('cn', 'w') as f:
    print(1, 2, 4, 0, file=f)
write_screen('n', T, 314, 1, 1)
