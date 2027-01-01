"""Rank six, weight 1152, nonconstant quotient matrices and a cubic factor."""
from itertools import product
from check_index6 import spaces,patterns
from functools import lru_cache

def kind(v):
    if v==0:
        return 0
    a,b,c,d,e,f=[v>>i&1 for i in range(6)]
    return 2 if a*f^b*e^c*d else 1

def label(v):
    return {(0,2):'0',(1,1):'A',(1,2):'B',(2,2):'C'}[tuple(sorted((kind(v),kind(v^33))))]

def span(S):
    out=[0]
    for u in S:
        out += [v^u for v in out]
    return out

@lru_cache(None)
def counts(d):
    return patterns(0,d)

def jcost(d,J):
    n=64>>d
    base=n*sum(3+'0ABC'.index(c) for c in J)
    if set(J)=={'A'}:
        assert d<=2
        return 16*18
    if J in ('0A','0B'):
        return 16*17
    return base

@lru_cache(None)
def fcost(d,F,kappa):
    n=64>>d
    base=n*sum(3+'0ABC'.index(c) for c in F)
    slopes=[([1,0,1,2],[1,2,1,0])[kappa][i]-3-i for i in map('0ABC'.index,F)]
    slopes.sort(reverse=True)
    return base+min(sum(a*b for a,b in zip(s,slopes))for s in counts(d))

def search():
    rows=set()
    for d in range(1,6):
        for S in spaces(5,d):
            A=span(S)
            images={''.join(sorted(label(u^v) for u in A)) for v in range(32)}
            for J,F in product(images,repeat=2):
                if set(F)=={'A'}:
                    continue
                j=jcost(d,J)
                for k in range(2):
                    f=fcost(d,F,k)
                    if 14*(j+f)<=16*361:
                        rows.add((d,J,F,k,j,f))
    return sorted(rows)

if __name__=='__main__':
    rows=search()
    for d,J,F,k,j,f in rows:
        print('dimension',d,'J',J,'F',F,'K',k,'costs',j,f,'in sixteenths')
    assert [(d,J,F,k) for d,J,F,k,j,f in rows]==[
        (1,'0A','0A',0),(1,'AB','0A',0),
        (2,'0AAB','0AAB',0),(2,'0AAB','AABB',0),(2,'AABB','0AAB',0),
        (3,'0AAAABBB','0AAAABBB',0)]
