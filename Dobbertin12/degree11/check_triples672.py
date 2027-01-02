"""Classify minimum-224 disjoint triples at weight 672. See triples672.md."""
import numpy as np
import check_triples640 as old
from check_triples640 import masks, forms, rank, word, group, p, A
from check_high640 import wh, anf, sig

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
            for f in np.where(abs((1 - 2 * Z).sum(1)) == 8 << k)[0]:
                M = Y[f] @ V % 2
                yield (k, d, A ^ M[x] ^ int((1 - 2 * Z[f]).sum() < 0))

MODELS = [
    (0, (1,), [0, 2, 4, 6, 10]),
    (0, (1,), [2, 4, 6, 10, 16]),
    (0, (1,), [0, 6, 12, 18]),
    (0, (1,), [2, 4, 6, 12, 18, 32]),
    (1, (1,), [0, 4, 6, 10]),
    (0, (9,), [6]),
    (0, (9,), [6, 18]),
    (0, (9,), [0, 4, 6, 18]),
    (0, (9,), [0, 1, 6, 20, 34]),
    (1, (9,), [0, 2, 4, 6]),
    (1, (9,), [0, 1, 4, 5, 6, 18]),
    (0, (1, 2), [0, 12]),
    (0, (1, 8), [0, 2, 4, 6]),
    (0, (1, 8), [0, 4, 6, 18]),
    (0, (1, 8), [0, 20, 34]),
    (0, (1, 8), [0, 4, 6, 18, 32, 48]),
    (1, (1, 8), [2, 4, 6, 16, 32, 48]),
    (0, (1, 10), []),
    (0, (1, 10), [0, 2, 20]),
    (0, (9, 18), [4, 5]),
    (0, (9, 18), [0, 1, 2, 3, 36]),
    (0, (1, 2, 8), [4, 16, 32, 48]),
    (0, (1, 8, 18), [4, 6, 32, 34]),
    (0, (9, 18, 36), []),
]

def model(i):
    """Truth table of the representative on its essential variables, core first."""
    k, d, M = MODELS[i]
    q = np.zeros(64, dtype=int)
    for m in M:
        q ^= p & m == m
    return word(k, d, A ^ q)[:1 << (7 + len(d) + 2*k)]


if __name__ == '__main__':
    from collections import defaultdict
    from check_high640 import rank as binary_rank
    import check_nine648 as cut
    assert sorted(cut.T10[128]) == [(0,1,8), (0,2,8), (0,3,8), (1,1,16), (1,2,16)]
    h = defaultdict(list)
    for k, d, B in census():
        h[k,d].append(B)
    distinct = set()
    raw = set()
    discarded = 0
    i = 0
    for (k,d), L in h.items():
        reps = list(group({0: {(k,d): L}}))
        print('pair count', k, 'slopes', d, 'completions', len(L), 'representatives', len(reps))
        for _, _, _, B in reps:
            if abs(wh(1-2*word(k,d,B)))[1:].max()>448:
                discarded += 1
                continue
            assert (k, d, anf(A ^ B)) == MODELS[i], (k,d,anf(A ^ B), MODELS[i])
            t = model(i)
            n = len(t).bit_length()-1
            full = word(k, d, B)
            assert np.array_equal(full, np.tile(t, 1 << (11-n)))
            w = abs(wh(1-2*full))
            assert w[0] == 704 and w[1:].max() == 448 and full.sum() == 672
            assert binary_rank([int(j) for j in np.flatnonzero(w)]) == n
            assert max(m.bit_count() for m in anf(t)) == 3
            raw.add(tuple(sorted(map(int,w))))
            distinct.add(sig(full))
            print(' model', i, 'dimension', n, 'correction', MODELS[i][2])
            i += 1
    print('total candidates',sum(map(len,h.values())),'representatives', i,
          'distinct spectra',len(raw), 'distinct signatures',len(distinct))
    assert i == len(MODELS) == len(distinct) == 24
    assert len(raw) == 23 and discarded == 1
