"""Check the dual-degree obstruction on fourteen variables.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Use Python 3.10+ with assertions enabled. This script uses the standard
library only. Bits i and 7+i represent opposite coordinates. The generators
are simultaneous rotations of the two layers, and their interchange.
"""
from itertools import combinations
from collections import Counter

N = 7
FULL = 127


def bits(x):
    while x:
        yield (x & -x).bit_length()-1
        x &= x-1


def xor(items):
    v = 0
    for t in items:
        v ^= t
    return v


def subsets(n,k):
    return [sum(1 << i for i in seq) for seq in combinations(range(n),k)]


def shift(x):
    return ((x >> 1) | (x << 6)) & FULL


def rot(x):
    return (shift(x >> 7) << 7) | shift(x & FULL)


def orbit(x):
    s = set()
    for _ in range(7):
        s.add(x)
        x = rot(x)
    return s


def swap(x):
    return (x >> 7) | ((x & FULL) << 7)


def expanded(x):
    return orbit(x) | orbit(swap(x))


def top_transform(x):
    # x is the support of a monomial in (t,t+z). Keep just degree four,
    # since the test uses disjoint pairs of quartic terms.
    u, v = x >> 7, x & FULL
    c = u
    while True:
        k = (((u ^ c) | v) << 7) | c
        if k.bit_count() == 4:
            yield k
        if not c:
            break
        c = (c-1) & u


def basis():
    # Process short orbits first, then eliminate by the largest t-degree.
    # Retrace all additions on the original orbit sums.
    reps = sorted(x for x in subsets(14,4) if x == min(expanded(x)))
    assert len(reps)==73
    piv = {}
    for i in sorted(reps, key=lambda x: len(expanded(x))):
        a = sum(1 << j for j in expanded(i))
        b = xor(1 << k for j in expanded(i) for k in top_transform(j))
        while b:
            p = max(bits(b), key=lambda k: ((k >> 7).bit_count(), k))
            if p not in piv:
                piv[p] = a,b
                break
            a ^= piv[p][0]
            b ^= piv[p][1]
    assert len(piv)==73
    return sorted([((p>>7).bit_count(),a,b) for p,(a,b) in piv.items()],reverse=True)


def signatures(a):
    # Q records the monomials fixed by swap. Omega counts pairs of swapped
    # monomials using four distinct opposite pairs, once each.
    signature = 0
    for m in bits(a):
        t, z = m >> 7, m & FULL
        if t==z and t in Qreps:
            signature ^= 1 << (5+Qreps.index(t))
        if t<z and t|z in Oreps:
            signature ^= 1 << Oreps.index(t|z)
    return signature


def pfaffian2(q):
    edges = [u for i in bits(q) for u in orbit(Qreps[i])]
    return sum((sum((a|b)==c for a,b in combinations(edges,2))%2)<<i
               for i,c in enumerate(Oreps))


def equations(supports):
    # For each representative 8-set, count disjoint pairs of 4-sets.
    # Bit r of matrix[i][j] is the coefficient of X_i X_j in equation r.
    words = {m:0 for m in subsets(14,4)}
    for i,p in enumerate(supports):
        for m in bits(p):
            words[m] |= 1<<i
    matrix = [[[0]*73 for _ in range(73)] for _ in range(7)]
    counts = Counter()
    for s in subsets(14,8):
        if min(orbit(s))!=s:
            continue
        d = (s >> 7).bit_count()
        if d==7:
            continue  # Impossible with terms of t-degree <=3.
        r = counts[d]
        counts[d]+=1
        for four in combinations(bits(s),4):
            u = sum(1<<i for i in four)
            if u > (s^u):
                continue
            for i in bits(words[u]):
                for j in bits(words[s^u]):
                    matrix[d][min(i,j)][max(i,j)] ^= 1<<r
    return matrix


def evaluate(q,x):
    acc=0
    while x:
        i=(x & -x).bit_length()-1
        for j in bits(x):
            acc ^= q[i][j]
        x &= x-1
    return acc


def solver(q,x,start,end):
    # After fixing lower-index variables the rest of this row group is
    # affine in [start,end) and independent of all variables >= end.
    assert not any(v for i,row in enumerate(q) for j,v in enumerate(row)
                   if j>=end or (i>=start and i!=j))
    assert not any(q[i][j] for i in range(8,start) for j in range(start,end))
    piv,ker={},[]
    for j in range(start,end):
        col = q[j][j] ^ xor(q[i][j] for i in bits(x))
        label = 1<<j
        while col:
            k = col.bit_length()
            if k not in piv:
                piv[k] = col,label
                break
            v,l = piv[k]
            col ^= v
            label ^= l
        else:
            ker.append(label)
    def solve(v):
        a=0
        while v:
            if v.bit_length() not in piv:
                return None
            p,b = piv[v.bit_length()]
            v ^= p
            a ^= b
        return a
    return solve,ker


def span(lst):
    L=[0]
    for x in lst:
        L.extend([x^y for y in L])
    return L


def table(p):
    # Boolean subset transform in the original layer coordinates.
    for i in range(14):
        d=1<<i
        p ^= (p & (((1<<16384)-1)//((1<<d)+1))) << d
    return p


def check(q):
    m = (q<<5)|pfaffian2(q)
    assert evaluate(M[6],m)==0
    s5,k5=solver(M[5],m,8,38)
    s4,k4=solver(M[4],m,38,68)
    s3,k3=solver(M[3],m,68,73)
    assert (len(k5),len(k4),len(k3))==(15,3,0)
    print('Q',q,'Omega',m&31,'linear ranks',30-len(k5),30-len(k4),5-len(k3))
    count=[0]*5
    passing=[0]*len(freq)
    first=s5(evaluate(M[5],m))
    assert first is not None
    for v in span(k5):
        y=m^first^v
        count[0]+=1
        r=s4(evaluate(M[4],y))
        if r is None:
            continue
        count[1]+=1
        for w in span(k4):
            z=y^r^w
            count[2]+=1
            h=s3(evaluate(M[3],z))
            if h is None:
                continue
            count[3]+=1
            mask=z^h
            if evaluate(M[2],mask) or evaluate(M[1],mask):
                continue
            count[4]+=1
            f=xor(tables[i] for i in bits(mask))
            for i,lin in enumerate(linear):
                if abs(16384-2*(f^lin).bit_count()) != 128:
                    break
                passing[i]+=1
            else:
                raise AssertionError(('Unresolved candidate',mask))
    print('Counts through the five stages',count)
    print('Passing successive frequencies',passing)


if __name__ == '__main__':
    Qreps,Oreps=[sorted(x for x in subsets(7,k) if x==min(orbit(x))) for k in (2,4)]
    B=basis()
    B.sort(key=lambda col: signatures(col[1]) or (256-col[0]))
    assert [d for d,a,b in B] == [3]*5+[2]*33+[1]*30+[0]*5
    assert [signatures(a) for d,a,b in B] == [1<<i for i in range(8)]+[0]*65
    tables=[table(a) for d,a,b in B]
    M=equations([b for d,a,b in B])
    assert all(not M[6][i][j] for i in range(73) for j in range(5,73))
    # Frequencies (t-mask,z-mask) mapped back to layer coordinates.
    freq=[0,1,128,3,5,11]
    freq=[((k&127)<<7) | ((k&127)^(k>>7)) for k in freq]
    linear=[sum(1<<j for j in range(16384) if (j&k).bit_count()%2) for k in freq]
    print('Frequency masks',freq)
    for q in (1,7):
        check(q)
    print('All candidates excluded.')
