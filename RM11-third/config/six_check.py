"""Verify the fiber obstruction for multiplicities 7,1,...,1."""
from collections import Counter
from functools import reduce
from itertools import combinations_with_replacement
from operator import xor

E = (1023,1021,1022,1012,1016,976,992,576,384,320,64,256,640,512,128,0)

def q(x):
    return (x & (x >> 1) & 341).bit_count() % 2

d = reduce(xor, (x for x in E if q(x)))
T = [e ^ d for e in E]
assert all((u & 63) == 51 for u in T if u >> 6)
w = [sum(q(u ^ e) for e in E) for u in range(1024)]
assert set(w) == {3,7,11,15}
triples = [u for u in range(64,1024) if w[u] == 3]
assert len(triples) == 6 and all((u & 63) == 51 for u in triples)
parity = [sum(t >> 6 == b for t in T) % 2 for b in range(16)]
assert parity[0] == 1
cuts = [[b for b in range(16) if (b & c).bit_count()%2] for c in range(1,16)]
counts = Counter()
for k in range(14,18):
    start = [k] + [r ^ 1 ^ (k%2) for r in parity[1:]]
    for extra in combinations_with_replacement(range(1,16), (32-sum(start))//2):
        f = [n + 2*extra.count(b) for b,n in enumerate(start)]
        assert sum(f) == 32
        if any(sum(f[b] for b in cut) < 8 for cut in cuts):
            continue
        counts[k] += 1
        if k + sum(f[u >> 6] > 0 for u in triples) < 20:
            continue
        assert k == 14
        assert all(any(u >> 6 == b for u in triples) for b in range(1,16) if f[b] == 1)
        assert sum(v >= 2 for v in f[1:]) <= 6
        assert 2 in f[1:]
assert counts == {14:228,15:9}
print("Model 6 excluded. Projected counts passing cuts",dict(counts))
