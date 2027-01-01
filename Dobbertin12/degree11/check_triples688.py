"""Classify minimum-224 disjoint triples at weight 688. See triples688.md."""
import numpy as np
import check_triples640 as old
from check_triples640 import masks, forms, rank, word, group, p, A
from check_high640 import wh, anf

cases = old.cases + [(1,2,4), (1,2,8),(1,2,12),(1,8,18),(1,10,20),(9,18,36)]
def census():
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
        for k in range(min(2,4-l)):
            for f in np.where(abs((1 - 2 * Z).sum(1)) == 6 << k)[0]:
                M = Y[f] @ V % 2
                yield (k, d, A ^ M[x] ^ int((1 - 2 * Z[f]).sum() < 0))

MODELS=[
    (1, (1,), []),
    (1, (1,), [0, 4, 10]),
    (1, (1,), [0, 12, 18]),
    (1, (9,), [0, 1]),
    (1, (9,), [0, 1, 18]),
    (1, (9,), [0, 1, 20, 34]),
    (1, (1, 2), [0, 4]),
    (1, (1, 10), [0, 2, 4, 6]),
    (1, (9, 18), []),
    (0, (1, 2, 4), [0]),
    (0, (1, 2, 12), [0, 4]),
    (0, (1, 10, 20), []),
    (1, (), [0, 1]),
    (1, (), [0, 2, 9]),
    (1, (), [0, 9, 18]),
    (1, (), [0, 4, 9, 18]),
    (1, (), [0, 1, 8, 9, 18]),
    (1, (), [2, 8, 9, 18, 36]),
]
def model(i):
    """Truth table of the representative on its essential variables, core first."""
    k, d, M = MODELS[i]
    q = np.zeros(64, dtype=int)
    for m in M:
        q ^= p & m == m
    return word(k, d, A ^ q)[:1 << (7 + len(d) + 2*k)]


def free():
    """No couplings. Permute the triples, keeping the cross matrix diagonal."""
    from itertools import permutations
    gl = np.array([sum(forms(v)[j] << j for j in range(3))
                   for v in permutations(range(1, 8), 3) if rank(v) == 3], dtype=np.uint8)
    assert gl.shape == (168, 64)
    pairs = (gl[:, None] | (gl[None, :, p >> 3] << 3)).reshape(-1, 64)
    perm = np.vstack([pairs, pairs[:, (p >> 3) | ((p & 7) << 3)]])
    for r in range(4):
        Q = np.bitwise_count(p & (p >> 3) & ((1 << r) - 1)).astype(int) % 2
        V = perm[(Q.astype(np.uint8)[perm] == Q).all(1)]
        W = wh(1-2*(A ^ Q))
        J = np.flatnonzero(abs(W) == 12)
        completions = {tuple(A ^ Q ^ forms((j,))[0] ^ int(W[j] < 0)): int(j) for j in J}
        reps = []
        while completions:
            B = np.array(next(iter(completions)))
            reps.append(B)
            for y in B[V]:
                completions.pop(tuple(y), None)
        print('cross rank', r, 'completions', len(J), 'representatives', len(reps))
        yield from reps


if __name__ == '__main__':
    from collections import defaultdict
    from check_high640 import rank as binary_rank
    import check_nine648 as cut
    assert sorted(cut.T10[96]) == [(0,3,6), (1,0,12), (1,1,12), (1,2,12)]
    h = defaultdict(list)
    for k, d, B in census():
        h[k,d].append(B)
    assert sum(map(len,h.values())) == 4048
    reps = []
    for (k,d), L in h.items():
        R = list(group({0: {(k,d): L}}))
        print('pair count', k, 'slopes', d, 'completions', len(L), 'representatives', len(R))
        reps.extend((k,d,B) for _,_,_,B in R)
    reps.extend((1,(),B) for B in free())
    distinct = set()
    for i,(k,d,B) in enumerate(reps):
        assert (k,d,anf(A ^ B)) == MODELS[i], (k,d,anf(A ^ B), MODELS[i])
        t = model(i)
        n = len(t).bit_length()-1
        full = word(k,d,B)
        assert np.array_equal(full, np.tile(t, 1 << (11-n)))
        w = abs(wh(1-2*full))
        assert w[0] == 672 and w[1:].max() == 480 and full.sum() == 688
        assert binary_rank([int(j) for j in np.flatnonzero(w)]) == n
        assert max(m.bit_count() for m in anf(t)) == 3
        # A zero nine-flat requires three nonzero frequencies totalling at least 1376.
        assert sum(sorted(map(int,w[1:]))[-3:]) < 1376
        distinct.add(tuple(sorted(map(int,w))))
        print('model', i, 'dimension', n, 'correction', MODELS[i][2])
    print('representatives',len(reps),'distinct absolute Walsh histograms',len(distinct))
    assert len(reps) == len(MODELS) == len(distinct) == 18
