"""Disjoint-triples classification at weight 640. Requires NumPy 2+."""
import numpy as np
from collections import Counter, defaultdict
from check_planes448 import wh

def masks(m):
    for x in range(1 << m):
        if x.bit_count() <= 2:
            yield x

def rank(c):
    s = {0}
    for y in c:
        s.update([z ^ int(y) for z in s])
    return len(s).bit_length() - 1
cases = [(1,), (9,), (1, 2), (1, 8), (1, 10), (9, 18)]
forms = lambda d: list(np.array([np.bitwise_count(np.arange(64) & i).astype(int) % 2 for i in d]))

def census():
    p = np.arange(64)
    A = ((p % 8 == 0) ^ (p // 8 == 0)).astype(int)
    for k in range(3):
        for rank0, c in [(3, (1, 16)), (2, (1, 8)), (2, (0, 0))] + [(r, (4, 0)) for r in range(3)]:
            B = A ^ np.bitwise_count(p & p >> 3 & (1 << rank0) - 1).astype(int) % 2 ^ np.bitwise_count(p & (c[0] | c[1])).astype(int) % 2
            if abs(sum(1 - 2 * B)) != 12 << k:
                continue
            if sum(1 - 2 * B) < 0:
                B ^= 1
            yield (k, (), B)
    for d in cases:
        l = len(d)
        I = []
        for j in range(6):
            if rank(list(d) + I + [1 << j]) > l + len(I):
                I.append(1 << j)
        x = sum((np.bitwise_count(p & j).astype(int) % 2 << r for r, j in enumerate(I)))
        ks = x[np.sum(forms(d), axis=0) == 0]
        assert len(set(ks.tolist())) == len(ks) == 1 << 6 - l
        X = np.arange(1 << 6 - l)
        B0 = np.array([A[(x == i) & (np.sum(forms(d), axis=0) == 0)][0] for i in X])
        m = list(masks(6 - l))[1:]
        V = np.array([(X & v == v).astype(int) for v in m])
        Y = np.arange(1 << len(m))[:, None] >> np.arange(len(m)) & 1
        Z = B0 ^ Y @ V % 2
        for k in range(3 - l):
            for f in np.where(abs((1 - 2 * Z).sum(1)) == 12 << k)[0]:
                M = Y[f] @ V % 2
                yield (k, d, A ^ M[x] ^ int((1 - 2 * Z[f]).sum() < 0))

def word(k, d, B):
    x = np.arange(2048)
    i = x & 63
    A = ((i % 8 == 0) ^ (i // 8 == 0)).astype(int)
    U = A ^ B[i]
    for j, a in enumerate(d):
        U ^= (x >> 7 + j & 1) * (np.bitwise_count(a & i).astype(int) % 2)
    for j in range(k):
        U ^= (x >> 7 + len(d) + 2 * j & 1) * (x >> 8 + len(d) + 2 * j & 1)
    return A ^ U * (x >> 6 & 1)

def run():
    h = defaultdict(dict)
    nn = Counter()
    for k, d, B in census():
        T = word(k, d, B)
        W = abs(wh(1 - 2 * T))
        assert W[0] == 768
        nn[k, d] += 1
        if W[1:].max() > 384:
            continue
        l = tuple(sorted(((int(u), v) for u, v in Counter(W).items())))
        h[l].setdefault((k, d), []).append(B)
    assert sum(nn.values()) == 4038
    assert len(h) == 12
    print(nn)
    for i, (L, t) in enumerate(h.items()):
        assert len(t) == 1
        if (0, ()) in t:
            assert len(t[0, ()]) == 1
        print(i, L, [(a, len(b)) for a, b in t.items()])
    return h

def anf(B):
    s = B.copy()
    for j in range(6):
        I = [k for k in range(64) if k >> j & 1]
        s[I] ^= s[np.array(I) ^ 1 << j]
    return list(map(int, np.nonzero(s)[0]))

def tr(d, k):
    p = np.arange(64)
    r = np.sum(forms(d), axis=0) == 0
    for x in p[1:]:
        if r[x]:
            yield (p ^ x)[r]
    for i in range(6):
        for j in range(6):
            if i == j or i // 3 != j // 3:
                continue
            x = p ^ (p >> j & 1) << i
            if np.all(r == r[x]):
                yield x[r]
    if np.all(r == r[p >> 3 ^ (p & 7) << 3]):
        yield (p >> 3 ^ (p & 7) << 3)[r]
    if d == (9, 18):
        yield (p ^ (p & 9) << 1)[r]
        yield (p ^ (p & 18) >> 1)[r]

def group(h):
    for i, (L, t) in enumerate(h.items()):
        assert len(t) == 1
        if (0, ()) in t:
            assert len(t[0, ()]) == 1
        for (k, d), v in t.items():
            if not d:
                yield (i, k, d, v[0])
                continue
            r = np.sum(forms(d), axis=0) == 0
            X = {bytes(f[r].astype('uint8')): f for f in v}
            assert len(X) == len(v)
            ids = list(tr(d, k))
            while X:
                start = next(iter(X.values()))
                yield (i, k, d, start)
                del X[bytes(start[r].astype('uint8'))]
                orb = [start]
                for z in orb:
                    for x in ids:
                        key = bytes(z[x].astype('uint8'))
                        if key in X:
                            orb.append(X.pop(key))
p = np.arange(64)
A = ((p % 8 == 0) ^ (p // 8 == 0)).astype(int)
MODELS = [(0, (), [1, 9, 16, 18, 36]), (0, (), [0, 9, 18]), (0, (), [0, 4, 9, 18]), (0, (1,), []), (0, (1,), [0, 4, 10]), (0, (1,), [0, 12, 18]), (1, (1,), [0, 2, 4, 6]), (0, (9,), [0, 1, 18]), (0, (9,), [0, 1, 20, 34]), (0, (1, 2), [0, 4]), (0, (1, 10), [0, 2, 4, 6]), (0, (9, 18), [])]

def model(i):
    k, d, M = MODELS[i]
    q = np.zeros(64, dtype=int)
    for m in M:
        q ^= p & m == m
    return word(k, d, A ^ q)
if __name__ == '__main__':
    H = run()
    G = list(group(H))
    assert len(G) == 12
    for idx, (i, k, d, B) in enumerate(G):
        print(i, k, d, anf(A ^ B))
        assert idx == i and MODELS[i] == (k, d, anf(A ^ B))
        assert np.array_equal(model(i), word(k, d, B))
