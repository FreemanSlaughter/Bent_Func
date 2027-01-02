"""Boundary class b24 at weight 672. See b24_672.md."""
import check_high656hi as H
import check_finish656 as F
import numpy as np, ctypes as ct
from pathlib import Path
import json
from check_r10pairs import rank
from itertools import combinations
from collections import Counter
from itertools import combinations_with_replacement
from functools import cache
H.W=672; H.BASIC=294
F.lib=ct.CDLL('./small.so');F.lib.setup();F.lib.quick.restype=None
QF=np.zeros((59049,768),dtype=np.int32)
for ix in combinations_with_replacement(range(5),8):
    code=sum(9**i for i in ix)
    QF[code,144:]=H.E.J(code)[:624]
def ptr(a):
    return ct.c_void_p(a.ctypes.data)
from check_last624e import rows

@cache
def radical(p):
 r=rows(p)
 return frozenset(h for h in range(1,256) if all((h&w).bit_count()%2==0 for w in r))
def bound(p,r):
 R=[radical(int(q)) for q,t in zip(p,r) if t==3]
 assert all(len(t)==3 for t in R)
 z=Counter(h for t in R for h in t)
 n=len(R)
 extra=16*r.count(2)
 w24=extra+24*sum(v<=1 for v in r)+38*r.count(4)
 w28=extra+28*sum(v<=1 for v in r)+32*r.count(4)
 a=min([28*n]+[sum(16 if X==Y else 28 if X&Y else 32 for Y in R) for X in R])
 b=28*n-4*max(z.values(),default=0)
 return 3*(w24+a),3*(w28+b)
def post(n):
 d,A,get,top=H.prepare(n)
 mk=H.masks(n,d)
 X=np.arange(2048)
 _,r,*a=map(int,Path('gen'+n+'.in').read_text().split())
 terms=a[:r]
 cubics=[m for m in terms if m.bit_count()==3]
 triples=[p|q|v for p,q,v in combinations(cubics,3) if (p|q|v).bit_count()==9]
 assert triples==[895]
 total=sum(((X&m)==m).astype(int) for m in terms)
 T=total%2
 U=[1|(int(x)<<1) for x in np.flatnonzero(total%4==2)]
 L=[sum(1<<k for k,x in enumerate(U) if x>>i&1) for i in range(12)]
 def pairing(V):
    return rank([sum(((u&v).bit_count()%2)<<k for k,v in enumerate(V)) for u in L])
 assert pairing(L)==2 and pairing([u&v for u in L for v in L])==5
 data=json.loads(Path(__file__).with_name('b24rows672.json').read_text())
 pi=H.Pool(A,data['basic'])
 extra=H.Pool(A,data['extra'])
 rows=[]
 tally=Counter()
 @cache
 def slope(g):
    return np.array(H.slopes(d,g<<45,top,mk),dtype=np.int32) if d==10 else np.zeros(len(A),np.int32)
 inc=int(A.sum(0).max())
 K=np.array([(X>>i)&(X>>j)&1 for i in range(11) for j in range(i)],dtype=np.int16)
 for line in Path('left'+n).read_text().splitlines():
    g,hi,lo=map(int,line.split())
    q=(T+((g>>np.arange(55))&1).astype(np.int16)@K)%2
    w=abs(H.wh(1-2*q))
    f=tuple(sorted(Counter(map(int,w[w!=0]//16)).items(),reverse=True))
    u=d<11 and g<(1<<45)
    H.START=295 if u and f==((4,1024),) else 296
    b,e=H.budget((f,u))
    if H.START==296:b=(4*(np.arange(len(b))*2+1))//3
    ok=(e>=lo)&(e<=hi)
    b,e=b[ok],e[ok]
    x=np.ascontiguousarray(get(g),np.int32)
    mu=slope(g>>45)
    b=b.astype(np.int32);e=e.astype(np.int32)
    assert len(e) and 144<=e.min()<=e.max()<768
    Y=np.empty((len(e),len(A)),dtype=np.int32)
    ids=np.empty(len(e),dtype=np.int32)
    m=F.lib.refine(ptr(x),ptr(mu),len(A),ptr(b),ptr(e),len(b),inc,ptr(QF),ptr(Y),ptr(ids))
    if m<=0:
        tally['direct' if m==0 else 'quick']+=1
        continue
    live=[(int(b[i]),int(e[i])) for i in ids[:m] if not pi.certified(int(b[i]),Y[i])]
    if not live:
        tally['dual']+=1
        continue
    if g not in data['next']:
        z=F.compare(g,x,H.sj.ranks(x),d,top,mk,mu,live[0][1])
        tally[z]+=1
        continue
    C=np.zeros((len(A),3),np.int32)
    F.lib.improve(len(A),ptr(x),ptr(mu),ptr(C))
    for j,v in enumerate(H.sj.ranks(x)):
        a,t=bound(x[j],v.tolist())
        C[j,1]=max(C[j,1],a)
        C[j,2]=max(C[j,2],t)
    kept=[]
    for j in ids[:m]:
        B,E=int(b[j]),int(e[j])
        if (B,E) not in live:continue
        z=Y[j].copy()
        for l,(base,goal) in enumerate([(16,24),(24,28),(28,32)]):
            mask=(z>=base)&(E<C[:,l])
            z[mask]=np.maximum(z[mask],goal)
        if z.max()+8>B or extra.certified(B,z):continue
        if E<552 and any(F.lib.two_vol(ptr(p),E) for p in x):continue
        kept.append((B,E))
    if kept:rows.append((g,kept))
    else:tally['mixed']+=1
 print("model",n,"remaining masks",len(rows),"remaining budgets",sum(len(k) for g,k in rows),
       "other exclusions",dict(sorted(tally.items())),flush=True)
 listed=[str(g)+' '+' '.join('%d:%d'%v for v in row)for g,row in rows]
 assert listed==Path(__file__).with_name('b24_masks672.txt').read_text().splitlines()
 assert tally==Counter(direct=3108,quick=7143,dual=4301,stationary=284,mixed=71)

if __name__=='__main__':post('b24')
