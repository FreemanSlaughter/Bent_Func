"""Count zeros of J on affine seven-flats transverse to z. NumPy."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import factorial, prod
import numpy as np


def bits(n):
    return (np.arange(1 << n) >> np.arange(n)[:, None]) & 1


def walsh(v):
    v = v.copy()
    k = 1
    while k < len(v):
        t = v.reshape(-1, 2, k)
        first = t[:, 0].copy()
        t[:, 0] += t[:, 1]
        t[:, 1] = first-t[:, 1]
        k *= 2
    return v


e, y = bits(6), bits(4)
L = 1 ^ ((e.sum(0)//2) % 2)
S = np.isin(e.sum(0), [0, 5, 6]).astype(int)
Q = np.isin(y.sum(0), [0, 3, 4]).astype(int)
A = (y.sum(0) == 0).astype(int)
B = A ^ S[:, None] ^ (L[:, None]*Q)


def lists(n):
    x = np.array(list(combinations_with_replacement(range(8), n)))
    return x[np.bitwise_xor.reduce(x, 1) == 0]


def orbit_size(x):
    return factorial(len(x))//prod(factorial(z) for z in Counter(x).values())


def representatives():
    p = bits(3)
    maps = [np.bitwise_xor.reduce(p*np.array(t)[:, None], 0)
            for t in product(range(8), repeat=3)]
    G = np.array([r for r in maps if sorted(r) == list(range(8))])
    assert len(G) == 168
    for u in lists(7):
        images = np.sort(G[:, u], 1)
        if min(map(tuple, images)) != tuple(u): continue
        h = G[(images == u).all(1)]
        for v in lists(5):
            images = np.sort(h[:, v], 1)
            if min(map(tuple, images)) != tuple(v): continue
            c = h[(images == v).all(1)]
            ec = np.bitwise_xor.reduce((1-e)*u[:6, None], 0)
            yc = np.bitwise_xor.reduce(y*(v[:4] ^ v[4])[:, None], 0)
            f = ec[:, None] ^ yc
            if len(set(f.flat)) != 8: continue
            for a in range(8):
                if c[:, a].min() < a: continue
                mult = len(G)*orbit_size(u)*orbit_size(v)
                stab = int((c[:, a] == a).sum())
                assert mult % stab == 0
                yield f == a, mult//stab


def cost(H):
    assert H.sum() == 128
    V = (1-2*B)*H
    off = (V*(1-L[:, None])).sum()
    best = abs(walsh((V*L[:, None]).ravel())).max()
    return int((128+off-best)//2)


if __name__ == '__main__':
    spectrum = Counter()
    total = 0
    for H, mult in representatives():
        spectrum[cost(H)] += 1
        total += mult
    assert total == 1023*1022*1020*8
    print('Affine seven-flats', total//168, 'orbits', sum(spectrum.values()))
    print('Minimum zeros', min(spectrum), 'orbits at minimum', spectrum[min(spectrum)])
    assert min(spectrum) == 46 and spectrum[46] == 6
