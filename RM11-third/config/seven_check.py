"""Four-bit projection test for the sixteen-point model with multiplicities 5,3,1,...,1."""
from collections import Counter
from functools import reduce
from itertools import combinations_with_replacement, product
from operator import xor

E = (975,973,974,964,968,624,592,608,384,320,64,256,640,512,128,0)
B = range(16)

def q(x):
    return (x & (x >> 1) & 341).bit_count() % 2

def sign(x):
    return 1-2*q(x)

d = reduce(xor,(e for e in E if q(e)),0)
T = [e ^ d for e in E]
assert d == 627
for b in B:
    assert reduce(xor,((t & 63)^51 for t in T if t >> 6 == b),0) == 0
w = [sum(q(u ^ e) for e in E) for u in range(1024)]
assert set(w) == {3,7,11,15}
cost = [(n-3)//4 for n in w]
prefix = {}
for b,j in product(B,range(2)):
    prices = sorted(cost[64*b+a] for a in range(64) if q(a)==j)
    prefix[b,j] = [sum(prices[:r]) if r <= len(prices) else 100 for r in range(33)]
parity = [sum(t >> 6 == b for t in T)%2 for b in B]
target = reduce(xor,(16+(t >> 6) for t in T if q(t & 63)),0)
cuts = [tuple(b for b in B if (c & b).bit_count()%2) for c in range(1,16)]
affine = [set(c) for c in cuts + [()]]
affine += [set(B)-c for c in affine]
counts = Counter()
opts = [(14,) if 64*b in E else (-18,-10,-2,6) for b in B]
assert sum(len(r)==4 for r in opts)==8
rows = [[sign(i^j) for j in B] for i in B]
for z in product(*opts):
    h = []
    for row in rows:
        value = sum(x*y for x,y in zip(row,z))
        if value % 16:
            break
        h.append(value//16)
    if len(h)!=16 or sum(map(abs,h))>32:
        continue
    if len({(h[b]-parity[b])%2 for b in B})!=1:
        continue
    counts['signed'] += 1
    m = (32-sum(map(abs,h)))//2
    base = [max(0,-g) for g in h]
    need = target ^ reduce(xor,(16+b for b in B if base[b]%2),0)
    for extra in combinations_with_replacement(B,m):
        if reduce(xor,(16+b for b in extra),0)!=need:
            continue
        counts['moments'] += 1
        n = [base[b]+extra.count(b) for b in B]
        f = [h[b]+2*n[b] for b in B]
        if not all(8<=sum(f[b] for b in c)<=24 for c in cuts):
            continue
        counts['cuts'] += 1
        if sum(prefix[b,0][f[b]-n[b]] + prefix[b,1][n[b]] for b in B)>12:
            continue
        counts['cost'] += 1
        possible = [c for c in affine if all(f[b] for b in c)]
        if any(not any(b in c for c in possible) for b in B if f[b]==2):
            continue
        counts['affine'] += 1
        triples = sum(min(f[b],sum(w[64*b+a]==3 for a in range(64))) for b in B)
        assert triples == 20
        for b in B:
            if f[b]==1:
                assert [a for a in range(64) if w[64*b+a]==3]==[51]
        assert any(f[b]==2 for b in B)
        assert all(any(f[b]==1 for b in c) for c in possible if c)
assert counts == dict(signed=526, moments=8927, cuts=1325, cost=52, affine=4)
print("Model 7 excluded. Successive counts",dict(counts))
