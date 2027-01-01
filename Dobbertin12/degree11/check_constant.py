"""Residual rank-four factor at d=0, using sevenfold cost units."""
from itertools import combinations,product
from collections import Counter
from functools import reduce,lru_cache
from operator import xor
from check_layers import affine,extend,reduced

cap=[0,16,16,24,32,32,38,40,43,48,48]
index=extend((0,1,2,4,8,15))
def inside(x,b=0):
    return x&60==0 or (x^(b<<4))&51==0

def affine_reps():
    U=[x for x in affine() if reduced(x)]
    for y in affine():
        if list(y[:6])!=sorted(y[:6]):continue
        for u in U:
            if any(y[i]==y[i-1] and u[i]<u[i-1] for i in range(1,6)):continue
            for v in U:
                yield tuple(p+4*q+16*r for p,q,r in zip(u,v,y))

def affine_A(R,rem):
    # rem already includes J, inactive costs and the 10 active baseline charges.
    if rem<0:return False
    rest=[]
    for x in R[6:]:
        if x and inside(x):rem-=80
        else:rest.append(x)
    if rem<0:return False
    for w in range(64):
        P=rest.count(w)
        L=sum(inside(x^w) for x in rest)-P
        if w:
            bound=max(cap[t]+cap[P-t+L]for t in range(1+P//2))
        else:
            assert not L
            bound=max(2*t+cap[P-t]for t in range(1+P))
        if 16*(16*P+7*L-bound)>rem:return False
    return True

def A_cost(X):
    return sum(112 if inside(x) else 224 for x in X[:6] if x)
def planes():
    for q in combinations(range(16),4):
        if not reduce(xor,[index[i]for i in q]):
            yield tuple(int(i in q)for i in range(16))
def exceptional():
    # R differs from an affine map by a fixed vector h with nonzero y
    # times an affine plane. Normalize h_y=1.
    ct=Counter()
    cheap=[x for x in range(1,16)if inside(x)]
    for p in planes():
        odd=sum(p[:6])%2
        for h in range(16,32):
            # xor on A0 is h for odd, zero for even.
            target=h if odd else 0
            def candidates():
                if not odd:yield (0,)*6
                for k in range(1,3 if odd else 4):
                    for q in combinations(range(6),k):
                        for r in product(cheap,repeat=k-1):
                            a=target^reduce(xor,r,0)
                            if not a:continue
                            for t in (q if odd else q[:1]):
                                X=[0]*6;X[t]=a
                                for i,x in zip((j for j in q if j!=t),r):X[i]=x
                                if A_cost(X)<=336:yield tuple(X)
            for X in candidates():
                Y=extend(tuple(x^(h*s)for x,s in zip(X,p)))
                R=tuple(y^(h*s)for y,s in zip(Y,p))
                ct['tested']+=1
                rem=336-A_cost(R)
                if affine_A(R,rem):
                    ct['left']+=1
                    if ct['left']<3:print('example',p,h,R,rem)
    print('Plane case',ct,flush=True)
    assert not ct["left"]

@lru_cache(None)
def score(m):
    n=m.bit_count()
    if n<2:return 0
    if n==4 and reduce(xor,(index[i+6]for i in range(10)if (m>>i)&1)):
        return 192
    return 16*(9*n-cap[n])

def D_filter(R,rem,seen,ct):
    if rem<112:return
    R=R[6:]
    if 112*sum(inside(x,1)for x in R)>rem:return
    sets=[sum(1<<i for i,x in enumerate(R)if inside(x^w,1))for w in range(64)]
    if 5760-sum(8*cap[m.bit_count()]for m in sets)>rem:return
    layers=[]
    for A in (3,12):
        for w in range(64):
            if not w&A:layers.append(sum(1<<i for i,x in enumerate(R) if (x&(63^A))==w))
    if sum(2*score(m) for m in layers)>rem:return
    key=(rem,sets[0],tuple(sorted(set(sets))),tuple(sorted(layers)))
    if key in seen:return
    seen.add(key)
    bounds={}
    def add(m,v):
        if v:bounds[m]=max(bounds.get(m,0),v)
    for m in layers:add(m,2*score(m))
    for m in set(sets):
        s=m
        while s:
            add(s,score(s))
            if m==sets[0]:add(s,112*s.bit_count())
            s=(s-1)&m
    # Zero-frequency bounds share their index pool only when the
    # corresponding cell sets meet.
    @lru_cache(None)
    def best(m):
        return max([0]+[v+best(m^s) for s,v in bounds.items() if m&s==s])
    if best(1023)>rem:return
    # Reaching the ceiling with two cells unused would require identical
    # projected spectra and hence R on them.
    for i,j in combinations(range(10),2):
        if R[i]!=R[j] and best(1023^(1<<i)^(1<<j))==rem:return
    ct['D left']+=1
    print('D example',R,rem,best(1023),flush=True)
def main():
    seen=set();ct=Counter()
    for R in affine_reps():
        ct['tested']+=1
        # J >=464 plus 16 in sevenfold units by integrality.
        if any(x>>4 for x in R[:6]) and affine_A(R,5808-7*(464+6*32)-16-320-A_cost(R)):
            ct['A left']+=1
        D_filter(R,5808-7*(464+6*48)-16-112*sum(not inside(x,1)for x in R[:6]),seen,ct)
    print('Affine maps',ct,'D comparisons',len(seen),flush=True)
    assert not ct["A left"] and not ct["D left"]
if __name__=='__main__':
    main()
    exceptional()
