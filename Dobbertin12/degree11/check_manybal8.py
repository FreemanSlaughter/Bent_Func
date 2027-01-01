"""Balanced rank eight with affine internal cells, polar span dimension at least two."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product, combinations
from math import isqrt

def m(i):
    return 128-(128>>i)

def lower(triple):
    return max(Q(sum(map(m,triple)),4),{(1,1,1):64,(1,1,2):60}.get(tuple(sorted(triple)),46))

for r in (2,3):
    bounds=[]
    for u,v,w in combinations_with_replacement(range(5),3):
        if w>u+v or v==0:
            continue
        for tail in product(range(5),repeat=4):
            I=(0,u,v,w)+tail
            if I.count(0)!=8>>r:
                continue
            if any(I[a^b]>I[a]+I[b] for a,b in combinations(range(1,8),2)):
                continue
            j=max(lower((I[a],I[b],I[a^b])) for a,b in combinations(range(1,8),2))
            j=max(j,Q(sum(map(m,I)),8))
            s=256-sum(map(m,(u,v,w)))//2
            b=Q(sum(2**i for i in tail),4)
            root=Q(1+isqrt(s*1000000),1000)
            f=64-Q(s,4)+max(0,(16*s-128*b)/72,(16*s-128*root)/56)
            bounds.append((f+j,I))
    print('Balanced, polar dimension',r,'tuples',len(bounds),'minimum and pattern',min(bounds))
    assert min(bounds)[0]>Q(3128,28)
