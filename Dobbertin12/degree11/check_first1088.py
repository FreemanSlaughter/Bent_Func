"""Histogram bounds for the 41.24.96, 31.28.100, 13.52.76 profile."""
from itertools import combinations, product
from math import comb


def mon(mask, n=6):
    return sum(1 << i for i in range(1 << n) if i & mask == mask)


def fw(v):
    if len(v) < 2:
        return v
    a = fw(v[::2])
    b = fw(v[1::2])
    return [x+y for x,y in zip(a,b)] + [x-y for x,y in zip(a,b)]


def spectrum(word, support, n=6):
    return tuple(map(abs, fw([(-1)**(word >> i & 1) * (support >> i & 1)
                              for i in range(1 << n)])))


def hyperbolic():
    # Eliminate degree <=3 monomials on the 36-point complement of q.
    q = mon(3) ^ mon(12) ^ mon(48)
    C = mon(15) ^ mon(51) ^ mon(60)
    pivots = {}

    def reduce_on_complement(r):
        while (t := (r & ~q).bit_length()) in pivots:
            r ^= pivots[t]
        return t, r

    for m in range(64):
        if m.bit_count() <= 3:
            t, r = reduce_on_complement(mon(m))
            if t:
                pivots[t] = r
    assert len(pivots) == 35
    assert len({q & sum(1 << i for i in range(64)
                        if ((m & i).bit_count() + s) % 2)
                for m in range(64) for s in (0,1)}) == 128
    reps = []
    for i in range(64):
        if q >> i & 1:
            continue
        t, r = reduce_on_complement(C ^ (1 << i))
        assert not t
        v = spectrum(r, q)
        assert v.count(2) == 56 and v.count(14) == 8
        reps.append(r)
    assert len(reps) == 36
    triples = {tuple(sorted(spectrum(a ^ b ^ c, q)))
               for a,b,c in combinations(reps,3)}
    assert len(triples) == 2
    return triples


def rank_four():
    # Five variables y and t=q(y)+1 on the active section.
    q = mon(3,5) ^ mon(12,5)
    C = mon(15,5)
    spans = [0]
    for m in range(32):
        if m.bit_count() == 2:
            spans += [v ^ mon(m,5) for v in spans]
    assert len(spans) == 1024
    pairs = set()
    for u in spans:
        shift = sum(1 << i for i in range(5)
                    if ((C ^ (q & u)) & mon(1 << i,5)).bit_count() % 2)
        if not shift:
            continue
        active = u ^ 1 ^ (1 << shift)
        vals = [v for x in (active,active ^ q)
                for v in spectrum(x, (1 << 32)-1, 5)]
        pairs.add(tuple(sorted(vals, reverse=True)))
    assert len(pairs) == 4
    return pairs


B = hyperbolic()
D = rank_four()
L = max(sum(map(max, b, c)) for b,c in product(B,D))
assert L == 448
print("Hyperbolic triples", comb(36,3), "histograms", len(B))
print("Rank-four two-error histograms", len(D), "maximum opposite-order sum", L)
# All means listed as numerators over eight.
for e1, e2, num in [(1,0,49), (1,2,54), (3,0,54), (3,2,56), (7,0,60)]:
    assert 28*(e1+e2) + 16*(60-num) > 176
print("First 1088 profile, strict cost inequalities verified.")
