"""Gram ranks and weight-16 flat multiplicities, see mixed_b672.md."""
from itertools import combinations
from pathlib import Path
import numpy as np
from functools import cache
import check_high656hi as H
H.W=672
@cache
def polar(p):
    a=[0]*8
    for j in range(8):
        for i in range(j):
            if p>>(j*(j-1)//2+i)&1:
                a[j]|=1<<i;a[i]|=1<<j
    A=[0]
    M=0
    for z,r in enumerate(a):A+=[x^r for x in A]
    for x,t in enumerate(A):
        if not t:M|=1<<x
    assert M.bit_count()==4
    return [x for x in range(256) if M>>x&1],A
def scoreloss(n,g):
 d,A,get,top=H.prepare(n)
 p=get(g);r=H.sj.ranks(p)
 live=np.where((r==3).all(1))[0]
 R=np.loadtxt("c"+n,int)
 X=np.arange(2048);scores=A[live].sum(0)[X%1024]
 out=[]
 for i in live:
    a,b,c,j=R[i]
    z=H.par(X&a)+2*H.par(X&b)+4*H.par(X&c)
    u=[0]
    for t in np.flatnonzero(z==0):
        if t not in u:u+=[v^t for v in u]
    m=scores[np.array(u)^np.flatnonzero(z==j)[0]]
    P=[polar(int(v))for v in p[i]]
    @cache
    def cost(w):
        vals=m[np.arange(256)[None,:]^np.array(w)[:,None]].sum(0)
        return int(vals.max())*(16//len(w))
    best=0
    for idx in combinations(range(8),4):
        w={0}
        for j in idx:
            w={x^y for x in w for y in P[j][0]}
            if len(w)>16:break
        if len(w)>16:continue
        if len(w)==4:
            best=max(best,cost(tuple(sorted(w))))
            continue
        for t in ([0] if len(w)==16 else {min(x^v for v in w)for x in range(256)}-{0}):
            U=sorted(w|{x^t for x in w})
            if cost(tuple(U))<=best:continue
            if all(any((P[j][1][x]&y).bit_count()%2 for x in U for y in U) for j in idx):
                best=cost(tuple(U))
    out.append(best)
 return len(out),sum(out),(16*len(out))**2>33*sum(out),out

def rank(L):
 b={}
 for x in L:
    while x:
      j=x.bit_length()
      if j not in b:b[j]=x;break
      x^=b[j]
 return len(b)
def gram(n):
 d,r,*a=map(int,open('gen'+n+'.in').read().split())
 U=[(1|(x<<1)) for x in range(2048) if sum((x&m)==m for m in a[:r])%4==2]
 M=[sum(1<<i for i,x in enumerate(U)if x&(1<<j))for j in range(12)]
 V=[u&v for u in M for v in M]
 P=[sum(1<<i for i,v in enumerate(M)if (u&v).bit_count()%2)for u in M]
 Q=[sum(1<<i for i,v in enumerate(V)if (u&v).bit_count()%2)for u in M]
 return rank(P),rank(Q)
