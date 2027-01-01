"""Classify minimum-224 disjoint triples at weight 704 and check all phase profiles."""
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path
import subprocess

import numpy as np
from check_triples640 import masks, forms, rank, word, group, p, A
from check_triples688 import cases as prior, model as earlier
from check_high640 import wh, anf, rank as bitrank

cases = prior + [(1,2,4,8), (1,2,8,16), (1,2,8,20), (1,8,18,36)]
lines = Path(__file__).with_name('triples704_models.txt').read_text().splitlines()


def model(i):
    """Phase references 65-67 extend the weight-704 list to other weights."""
    if i == 65:
        return 7, sorted(anf(A) + [65])
    if i == 66:
        return 11, sorted(model(55)[1] + [100])
    if i == 67:
        return 9, anf(earlier(17))
    n, *a = map(int, lines[i].split())
    return n, a


def profile(n, a):
    """Return pair count, slope basis and rank on the separate annihilators."""
    assert all(m.bit_count() <= 3 for m in a)
    assert [m for m in a if not m & 64] == anf(A)
    Q = [m ^ 64 for m in a if m & 64]
    k = sum(m & 63 == 0 for m in Q if m >= 128)
    l = n - 7 - 2*k
    d = tuple(sum(m & 63 for m in Q if m & (128 << i)) for i in range(l))
    assert (d in cases or d == ()) and rank(d) == l
    B = A.copy()
    for m in Q:
        if m < 64:
            B ^= p & m == m
    x = np.arange(2048)
    t = sum(((x & m) == m).astype(int) for m in a) % 2
    assert np.array_equal(word(k, d, B), t)
    def ker(s):
        return [u for u in range(8) if all((u & (v >> s)).bit_count() % 2 == 0 for v in d)]
    X, Y = ker(0), ker(3)
    rows = []
    for u in X:
        def cross(v):
            return sum(bool(m & u) * bool(m & (v << 3)) for m in Q if m < 64) % 2
        rows.append(sum(cross(v) << j for j, v in enumerate(Y)))
    return k, d, rank(rows)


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
        for k in range((4 - l) // 2 + 1):
            for f in np.where(abs((1 - 2 * Z).sum(1)) == 4 << k)[0]:
                M = Y[f] @ V % 2
                yield (k, d, A ^ M[x] ^ int((1 - 2 * Z[f]).sum() < 0))

def free():
    """No couplings. Permute the triples, keeping the cross matrix diagonal."""
    gl = np.array([sum(forms(v)[j] << j for j in range(3))
                   for v in permutations(range(1, 8), 3) if rank(v) == 3], dtype=np.uint8)
    assert gl.shape == (168, 64)
    pairs = (gl[:, None] | (gl[None, :, p >> 3] << 3)).reshape(-1, 64)
    perm = np.vstack([pairs, pairs[:, (p >> 3) | ((p & 7) << 3)]])
    for r in range(4):
        Q = np.bitwise_count(p & (p >> 3) & ((1 << r) - 1)).astype(int) % 2
        V = perm[(Q.astype(np.uint8)[perm] == Q).all(1)]
        W = wh(1-2*(A ^ Q))
        assert not np.isin(abs(W), [8, 16]).any()
        J = np.flatnonzero(abs(W) == 4)
        completions = {tuple(A ^ Q ^ forms((j,))[0] ^ int(W[j] < 0)): int(j) for j in J}
        reps = []
        while completions:
            B = np.array(next(iter(completions)))
            reps.append(B)
            for y in B[V]:
                completions.pop(tuple(y), None)
        print('cross rank', r, 'completions', len(J), 'representatives', len(reps))
        yield from reps


def reps():
    h = defaultdict(list)
    for k, d, B in census():
        h[k, d].append(B)
    for (k, d), L in h.items():
        R = list(group({0: {(k, d): L}}))
        print('pairs', k, 'slopes', d, 'completions', len(L), 'representatives', len(R))
        for _, _, _, B in R:
            yield k, d, B
    for B in free():
        yield 0, (), B


def classify():
    words = []
    for k, d, B in reps():
        t = word(k, d, B)
        W = wh(1-2*t)
        assert t.sum() == 704 and W[0] == 640 and W[64] == 512
        if abs(W[1:]).max() > 512:
            continue
        n = 7 + len(d) + 2*k
        assert bitrank([int(j) for j in np.flatnonzero(W)]) == n
        # A zero nine-flat needs a signed sum of three coefficients equal to 1408.
        for v,w in combinations(np.flatnonzero(abs(W[1:]) >= 384) + 1, 2):
            h = W[[v,w,v ^ w]]
            assert abs(h).sum() < 1408 or h.prod() < 0
        words.append(' '.join(map(str, [n,*anf(t[:1 << n])])))
    result = subprocess.run(['./equiv'], input='\n'.join(words)+'\n',
                            text=True, capture_output=True, check=True)
    assert result.stdout.splitlines() == lines
    dims = Counter(model(i)[0] for i in range(len(lines)))
    assert dims == {7:7, 8:12, 9:17, 10:16, 11:13}
    print('after minimum test', len(words), 'affine classes', len(lines))
    print('dimensions', sorted(dims.items()), 'zero nine-flats', 0)


# All references needing a new comparison. The other profiles use a direct
# proof from 688 (never a quotient-bent transfer), or the two-pair proof at 680.
new = [0,1,3,10,12,15,17,18,21,22,24,25,26,27,29,30,31,33,37,40,41,44,46,
       47,48,50,52,53,54,55,56,57,58,60,63,65,66,67]
old = [0,1,2,5,6,7,8,9,10,11,12,13,14]


def transfers():
    def invariants(d):
        return len(d), tuple(sorted([rank([v & 7 for v in d]), rank([v >> 3 for v in d])]))

    # The projection dimensions determine the two intersection dimensions.
    all_types = {(l, (a,b)) for l in range(5) for a in range(4) for b in range(a,4)
                 if b <= l <= a+b}
    assert len(cases)+1 == len(all_types)
    assert {invariants(d) for d in cases+[()]} == all_types
    expected = {(k,d,r) for d in [()]+cases for k in range((4-len(d))//2+1)
                for r in range(4-invariants(d)[1][1])}
    assert len(expected) == 55
    profiles = defaultdict(list)
    for i in range(65):
        profiles[profile(*model(i))].append(i)
    print('profiles at weight 704', len(profiles))
    assert len(profiles) == 41
    refs = {profile(*model(i)): str(i) for i in new}
    for i in old:
        t = earlier(i)
        refs[profile(len(t).bit_length()-1, anf(t))] = '688/' + str(i)
    for r in range(4):
        refs[2,(),r] = '680/' + str(r)
    assert set(refs) == expected and len(refs) == len(new)+len(old)+4
    assert set(profiles) <= expected
    counts = np.loadtxt(Path(__file__).with_name('phase_tri704_checks.txt'), dtype=np.int64)
    assert counts.shape == (len(new),8) and counts[:,0].tolist() == new
    assert (counts[:,3] == counts[:,4:].sum(axis=1)).all()
    assert counts[:,1:].sum(axis=0).tolist() == [119132362,105936798,98295,70969,27281,36,9]
    print('profiles for all weights', len(refs), 'new comparisons', len(new))
    for key, ref in sorted(refs.items()):
        print(key, 'reference', ref, 'classes at 704', profiles.get(key, []))


if __name__ == '__main__':
    classify()
    transfers()
