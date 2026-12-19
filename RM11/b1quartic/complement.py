"""Check all possible affine perturbations of J pi on four bits."""
from endpoint import Q, pi, shift, pair
from itertools import product
from collections import Counter

def J(v):
    return ((v & 5)<<1) | ((v & 10)>>1)

def h(r,y):
    return shift(y)^pair(r,pi(y))

def radical(r):
    return {y for y in range(1,16)
            if all(h(r,x)^h(r,y)^h(r,x^y)==0 for x in (1,2,4,8))}

def check():
    Z={r for r in range(16) if Q(r)==0}
    D={r:radical(r) for r in Z}
    assert all(len(R)==3 for R in D.values())
    counts=Counter()
    for c in Z:
        # The values at the four basis vectors may be arbitrary members of Z.
        pos=[[r^J(pi(i))^c for r in Z] for i in (1,2,4,8)]
        for A,B,C,E in product(*pos):
            counts['examined']+=1
            L=[J(pi(y))^c^(A if y&1 else 0)^(B if y&2 else 0)
               ^(C if y&4 else 0)^(E if y&8 else 0) for y in range(16)]
            if set(L)!=Z:
                continue
            counts['surjections']+=1
            S={y for y in range(16) if L.count(L[y])==1}
            if any(y^d in S for y in S for d in D[L[y]]):
                continue
            counts['noncolliding']+=1
            if all(sum((y^i) in D[L[y]] for y in S)<=4 for i in range(16)):
                counts['survivors']+=1
    print(counts)
    assert counts['examined']==100000 and counts['surjections']==1024
    assert counts['survivors']==0

if __name__=='__main__':
    if not __debug__:raise SystemExit("Assertions required.")
    check()
