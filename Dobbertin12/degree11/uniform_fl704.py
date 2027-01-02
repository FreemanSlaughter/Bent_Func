"""Uniform defect bounds for three cubic parts with positive third rank."""
from itertools import combinations, product
from collections import Counter
import numpy as np
from check_full704 import X, gram, remaining
from top_b688 import MON, bits, pack, inconsistent, kernel

if not __debug__:
    raise RuntimeError('Run without -O')


def uniform(A, r, u):
    # Moments through degree three. Bit zero represents the constant term.
    base = Counter(x|y|z for x,y,z in combinations(A,3))
    other = [Counter(x|y|q for x,y in combinations(A,2)) for q in MON[2]]
    def coeff(t):
        def moment(V):
            return sum(n for k,n in V.items() if k|t == 2047) % 2
        return moment(base) | pack(1+i for i,V in enumerate(other) if moment(V))

    aff = [0]+MON[1]
    quad = aff+MON[2]
    vals = {x|y:coeff(x|y) for x in aff for y in quad}
    M = np.array([[vals[x|y] for y in quad] for x in aff], dtype=np.int64)
    assert M[:,:12].max()==M[0].max()==1
    W = kernel([pack(i for i,z in enumerate(row) if z) for row in M[1:,:12]])
    assert len(W)==11-r
    if u:
        col = next(i for i,x in enumerate(M[0]) if x)
        M ^= M[:,col,None]*M[0]
        H = np.array([np.bitwise_xor.reduce(M[[1+i for i in bits(w)]],axis=0)
                      for w in W])
        def row(x):
            return np.bitwise_xor.reduce(H[list(bits(x))],axis=0)
        assert u in (1,2)
        for y in ([0] if u==1 else range(1,1<<len(W))):
            assert inconsistent(z for x in range(1,1<<len(W))
                                if (x&y).bit_count()%2==0 for z in row(x))
    return r+2+2*u


def span(rows):
    s = {0}
    for y in rows:
        s |= {x^y for x in s}
    return s


def dim(rows):
    return len(rows)-len(kernel(rows))


def slices(tag,A,labels,cutoff):
    # Work in the original eleven coordinate positions throughout.
    D = [1<<i for i in labels]
    U = [i for i in MON[1] if i not in D]
    L = sorted(span(D))
    Z = sorted(span(U))
    def matrix(t):
        return tuple(sum(u^a^t for a in A if a&sum(D)==t and (a^t)&u) for u in U)
    mats = [matrix(t) for t in D]
    def combine(a,b):
        return tuple(x^y for x,y in zip(a,b))
    assert all(a&sum(D) for a in A)
    offsets = [(0,)*len(U)]
    for p in mats:
        offsets += [combine(p,o) for o in offsets]

    # Some label has rank at most two. Translate it to the origin.
    assert len(L)*len(Z)//4 < cutoff
    polars = {tuple((a if b&u else 0) ^ (b if a&u else 0) for u in U)
              for a,b in combinations(Z,2)}
    assert len(polars)==1+(len(Z)-1)*(len(Z)-2)//6
    keep = []
    for p in polars:
        ranks = [dim(combine(p,o)) for o in offsets]
        bound = sum(len(Z)>>(r//2) for r in ranks)
        if bound>=cutoff:
            assert 0 in ranks
            keep.append(p)

    # Translate once more, placing the zero polar at the origin.
    ranks = [dim(o) for o in offsets]
    assert len(keep)==len([r for r in ranks if r<=2])
    assert len(set(offsets))==len(L)
    costs = [len(Z)>>(r//2) for r in ranks]
    slack = sum(costs)-cutoff
    assert 0<=slack<costs[0]
    def signs(ms):
        return sum((-1)**sum((z&m)==m for m in ms) for z in Z)
    for j,t in enumerate(D):
        q = [a^t for a in A if a&sum(D)==t]
        assert signs(q)==costs[1<<j]
        if costs[1<<j]<=slack:
            # In b363, failure at t forces failure also at t+D[0].
            assert tag=='b363' and j in (1,2)
            assert all(a&sum(D)!=t+D[0] or (a^t^D[0]) in span(mats[j]) for a in A)
            assert not (span(mats[0]) & span(mats[j]))-{0}
            assert signs(q+[a^D[0] for a in A if a&sum(D)==D[0]])==costs[1+(1<<j)]
            assert costs[1<<j]+costs[1+(1<<j)]>slack

    # Slopes on the singletons are now in their respective polar images.
    # Core translations act on the slope tuple by the corresponding rows.
    shifts = [tuple(m[k] for m in mats) for k in range(len(U))]
    shifts = [tuple(x>>11*j & 2047 for j in range(len(D))) for x in
              span([sum(c<<11*j for j,c in enumerate(v)) for v in shifts])]
    free = set(product(*(span(m) for m in mats)))
    tests = 0
    hits = []
    while free:
        v = min(free)
        free -= {combine(v,s) for s in shifts}
        tests += 1
        mixed = [t|i for t,w in zip(D,v) for i in U if i&w]
        ms = A+mixed
        c = [signs([a&sum(U) for a in ms if a&t==a&sum(D)]) for t in L]
        M = [i for i in L if i.bit_count()<=2]
        S = [0]
        for a in M:
            h = pack(i for i,t in enumerate(L) if a&t==a)
            S += [x^h for x in S]
        for mask in S:
            w = 1024-sum((-z if (mask>>i)&1 else z) for i,z in enumerate(c))//2
            if 2048-2*w>=cutoff:
                assert not mixed or w!=720
                hits.append(w)
                if w==720:
                    assert tag=='b363' and mask==0
                    z = sum(((X&a)==a).astype(int) for a in A)
                    assert (z&1).sum()==720 and gram(z&1,z>>1&1)[:3]==(4,11,18)
    print(tag,'polars',len(polars),len(keep),'ranks',*ranks,
          'slope orbits',tests,'weights',*sorted(hits))
    return sorted(hits)


def main():
    models = {t:[a for a in m if a.bit_count()==3] for t,m in remaining()}
    for tag,r,u in [('b362',6,2),('b363',4,1),('h101',8,0)]:
        print(tag,'beta',uniform(models[tag],r,u))
    assert slices('b363',models['b363'],(0,9,10),608)==[704,720]
    assert slices('h101',models['h101'],(0,4,7,8),624)==[696,704]

if __name__=='__main__':
    main()
