"""Construct affine models for sixteen exceptional points."""
from itertools import combinations_with_replacement, permutations

def q(x):
    return ((x & (x >> 1)) & 341).bit_count() % 2

def dot(x, y):
    return (x & y).bit_count() % 2

def permutations16():
    base = [i for i in range(16) if q(i)]
    def extend(points):
        r = [0]*16
        for i in range(16):
            s = points[5]
            for j in range(5):
                if (i >> j) & 1:
                    s ^= points[j] ^ points[5]
            r[i] = s
        return r
    index = extend(base)
    assert len(set(index)) == 16
    for p in permutations(base):
        t = extend(p)
        yield tuple(t[index.index(i)] for i in range(16))

def models(size):
    group = list(permutations16())
    odd = [i for i in range(16) if q(i) == (size == 6)]
    seen = set()
    for extra in combinations_with_replacement(range(16), (16-size)//2):
        if extra in seen: continue
        stab = []
        for p in group:
            y = tuple(sorted(p[i] for i in extra))
            seen.add(y)
            if y == extra: stab.append(p)
        labels = sorted(odd + list(extra)*2)
        if any(sum(dot(i,a) for i in labels) not in range(4,13) for a in range(1,16)):
            yield None, []
            continue
        yield labels, [labels.index(i) for i in sorted(set(labels)) if min(p[i] for p in stab) == i]

def points(labels):
    basis = []
    # Iterate over length-15 binary vectors of zero parity and zero label sum.
    part = {0:[0]}
    for i, a in enumerate(labels[:15]):
        b = {x^a^16:[v|(1<<i) for v in vals] for x, vals in part.items()}
        for x, vals in b.items(): part.setdefault(x,[]).extend(vals)
    vs = part[0]
    assert len(vs)==1024
    while len(vs)>1:
        a = vs[1]
        b = next(v for v in vs if dot(v,a))
        basis.extend([a,b])
        vs = [v for v in vs if not dot(v,a) and not dot(v,b)]
    E = [sum(((a>>j)&1)<<i for i,a in enumerate(basis)) for j in range(16)]
    assert len(basis)==10 and len(set(E))==16
    return E
