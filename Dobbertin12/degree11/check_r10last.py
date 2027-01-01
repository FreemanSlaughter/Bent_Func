"""Eliminate (4,5) at t=1056. See r10last.md."""
from check_r10joint import *
from itertools import combinations,permutations
from functools import lru_cache

E=[1<<i for i in range(10)]
def cov(p,x):
    r=0
    for a in p:
        for e in E:
            if a&e&x:
                r^=a^e
    return r

def basis(p):
    r,s,t=[x for x in range(1,1024) if not cov(p,x)]
    assert r^s==t
    return r,s

def isotropic(p,r,s):
    # Replicate on a complement to <r,s> inside its Q-orthogonal space.
    a,b=cov(Q,r),cov(Q,s)
    W={0,r,s,r^s};v=[]
    for x in range(1024):
        if x in W or (x&a).bit_count()%2 or (x&b).bit_count()%2:
            continue
        v.append(x)
        W.update([u^x for u in W])
    assert len(v)==6
    def sub(p):
        return sum(1<<k for k,(i,j) in enumerate(combinations(range(6),2))
                   if (v[j]&cov(p,v[i])).bit_count()%2)
    H=set()
    for i in E:
        for j in E:
            if i&a and j&b and i!=j:
                H^={i|j}
    return sub(p),sub(Q),hr(H^set(p))

@lru_cache(None)
def sixrank(x):
    return hr([E[i]+E[j] for k,(i,j) in enumerate(combinations(range(6),2)) if x>>k&1])

@lru_cache(None)
def plane(p,q):
    assert sixrank(q)==sixrank(p^q)==3
    h=sixrank(p)
    assert h in [2,3]
    sizes=(28,36,36,36) if h==3 else (40,32,32,32)
    I=range(1<<15)
    def d(n,r):
        a,b=sixrank(r),sixrank(r^p)
        if n==32 and a+b==h:
            return (n-(32>>min(a,b)))//2
        return max(0,(n-(32>>a)-(32>>b))//2)
    T={n:[d(n,r) for r in I] for n in set(sizes)}
    for i,j,k,l in set(permutations(sizes)):
        a,b,c=T[i],T[j],T[k]
        X=[a[r]+b[r]+c[r^q] for r in I]
        Y=[a[r]+c[r]+b[r^q] for r in I]
        Z=[a[r]+b[r^q]+c[r^q] for r in I]
        ym,zm=min(Y),min(Z)
        ys=sorted((Y[r],r) for r in I)
        for x in I:
            if X[x]+ym+zm+l>=80:
                continue
            for val,y in ys:
                if X[x]+val+zm+l>=80:
                    break
                assert X[x]+val+Z[x^y]+l>=80
    return True

def test(p):
    allowance,_,_=bound(p,4,5)
    if allowance<0:
        return 0
    r,s=basis(p)
    D=60
    cat=1
    if not (cov(Q,r)&s).bit_count()%2:
        a,b,h=isotropic(p,r,s)
        assert h in (3,4)
        assert plane(a,b)
        D=64 if h==4 else 60
        cat=2
    F,U=sq(Q),sq(p)
    def floor(H):
        return gram(tuple(sorted(mul(H,p))))
    f,u,v=floor(F),floor(U),floor(F^U)
    assert u==40
    # Compare the three lower bounds against the entire available cost.
    budget=allowance+2048*f+1536*u+1536*v
    assert budget < 2048*f+1536*64+1536*v
    assert budget < 2048*max(f,D)+1536*56+1536*max(v,D)
    assert budget < 512*max(f,D)+1536*(2*D+20+40)
    return cat
if __name__=='__main__':
    from collections import Counter
    result=Counter(test(p) for p in forms() if (hr(p),hr(set(p)^set(Q)))==(4,5))
    print(result)
    assert result=={0:9,1:8,2:10}
