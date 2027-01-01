"""Normalization of the linear star in six index bits."""
from itertools import product
from functools import reduce
from operator import or_
from collections import Counter

def span(basis):
    L=[0]
    for b in basis: L += [x ^ b for x in L]
    return L

mask=(1<<64)-1
a=[sum(1<<x for x in range(64) if x>>i&1) for i in range(6)]
F=span(a)
for d in (2,3,4):
    A=span(a[:d])
    choices=[]
    for i in range(1,d):
        choices.append([a[i]&f for j,f in enumerate(F)
                        if not (j>>i&1 or i==1 and j&1)])
    ct=Counter()
    for row in product(*choices):
        M=[0]+list(row)
        B=span(M)
        h=sum((x&(~q)).bit_count() for x,q in zip(B,A))
        if h>=16*(1<<(d-2)):continue
        delta=h//(1<<(d-2))
        if h==0:
            assert reduce(or_,M)==0
            continue
        assert delta >= (12 if d==4 else 8)
        supports=[reduce(or_,(m^(b&ai) for m,ai in zip(M,a))) for b in F+[mask^b for b in F]]
        S=min(supports,key=int.bit_count)
        assert S.bit_count()==16
        if d==3 and delta==8:
            assert all((S>>i&1)==(S>>(i%8)&1) for i in range(64))
        ct[delta]+=1
    print('Linear star',d, sorted(ct.items()))
