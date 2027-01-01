"""Weight 1152 one varying direction, all pairs of half-ranks. Rational arithmetic."""
from math import isqrt
from fractions import Fraction as Q
from itertools import product,combinations
from functools import lru_cache
from collections import defaultdict

def span(basis):
    rows=[0]
    for b in basis: rows += [c^b for c in rows]
    return rows
x=[sum(1<<j for j in range(32) if j>>i&1) for i in range(5)]
mask=(1<<32)-1
tp=x[0]&x[1]^x[2]&x[3]
aff=span(x+[mask])

@lru_cache(None)
def info(N):
    T=tp^(x[0]^x[1] if N==12 else x[4])
    vals=set()
    for p in span([a&b for a,b in combinations(x,2)]):
        for y in (p^a for a in aff):
            if y: vals.add((int(p!=0)+(p==tp),(y&~T).bit_count(),(y&T).bit_count()))
    return sorted((c,a,b) for c,a,b in vals if not any(c==d and a>=u and b<=v and (a,b)!=(u,v) for d,u,v in vals))

def group(n,l,R):
    if not n:return 0
    assert l
    upper=Q(isqrt(n*l*10**8)+1,10000)
    return max(0,(Q(n*18,2**R)-32*upper)/28)

@lru_cache(None)
def F(N,R,h,t):
    best=100
    for l in range(h,6-2*R):
        D={0:0}
        for c,count in enumerate([(1<<(l-h))-1,((1<<h)-1-t)<<(l-h),t<<(l-h)]):
            for _ in range(count):
                new={}
                for j,r in D.items():
                    for e,p,q in info(N):
                        if e==c:new[j+p]=max(new.get(j+p,0),r+q)
                D=new
        for j,r in D.items():
            div=1<<max(0,l-1)
            lower=([0,4,6,8,10,11] if N==12 else [0,6,10,12,14,15])[l-h]
            inactive=max(-(-j//div),lower)
            if inactive>N:continue
            active=min(r//div,32-N)
            term=min(group(n,(1<<l)-1,R)+(32-N-n)*(Q(18,2**R)-2)/28 for n in range(active+1))
            value=Q(N,2)*(1-Q(1,2**R))+Q(inactive,2**(R+1))+term
            best=min(best,value)
    return best

@lru_cache(None)
def sub(h,t,R):
    return [(u,v) for u in range(max(h-2*R,0),min(h,5-2*R)+1) for v in range(t if h==u else 0,min(u,t)+1)]

def J(R,u,v):
    return 16*(1-Q(1,2**R))+max(2 if R==0 else 0,Q(8*((1<<u)-1)+4*v,2**(u+R)))

@lru_cache(None)
def constant(N):
    n=32-N
    return Q(N,4)+min((n-b)*Q(3,14)+group(b,1,1) for b in range(n+1))

pairs=['01','02','11','12','22']
out=defaultdict(set)
for P,S in product(pairs,repeat=2):
 a,b=map(int,P)
 c,d=map(int,S)
 if max(1,b-a,d-c)>min(a+b,c+d):continue
 for h in range(6):
  for t in range(1+min(h,1)):
   for (u,U),(v,V) in product(sub(h,t,a),sub(h,t,b)):
    j=J(a,u,U)+J(b,v,V)
    if P=='01':
        j=max(j,13)
        if h==2 and v==0:j=max(j,15)
    if P=='02' and h<=1 and not v:j=max(j,J(0,u,U)+Q(25,2))
    if P=='11':
        if u+v<h-1:continue
        if S=='02' and u+v<h:continue
        j=max(j,18)
    for (w,W),(r,R),N in product(sub(h,t,c),sub(h,t,d),(12,16)):
        if a==c==0 and b==d and (v,V)!=(r,R):continue
        if P=='01' and S=='11' and max(w,r)>1+v:continue
        if P=='01' and S=='12' and r>v:continue
        if P=='11' and S=='01' and r>1+min(u,v):continue
        extra=0
        if c<2 and d==2:extra=Q(48,28)
        if P=='01' and S=='22' and max(w,r)>v:extra=Q(48,28)
        f=F(N,c,w,W)
        g=F(28-N,d,r,R)
        if S=='01':
            # active parity when the common cubic vector is nonconstant, or constant
            extra=min(Q(8 if N==12 else 6,1)*Q(3,14),max(0,constant(28-N)-g))
        if j+f+g+extra>Q(361,14):continue
        out[P,S].add(h)
        if (P,S)==('11','01'):
            assert h in (1,2,3)
            if h<3:assert min(u,v)==0
            if h==3:assert min(u,v)>=1
        if (P,S)==('11','11'):
            assert h==2 and t and sorted([u,v])==[0,1] and j==18
            assert sorted([U,V])==[0,0]
        if (P,S)==('01','01'):pass
for pair in sorted(out):print('J,F half-ranks',pair,'polar dimensions',sorted(out[pair]))
assert set(out)<={('01','01'),('01','11'),('11','01'),('11','11')}
