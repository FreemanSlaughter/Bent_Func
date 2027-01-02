import check_high656hi as H
from gram_b672 import gram,scoreloss
import check_finish656 as F
import numpy as np, ctypes as ct
from pathlib import Path
import sys, json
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
def polrad(p):
 rows=[0]*8
 for i in range(8):
    for j in range(i):
        if (int(p)>>(i*(i-1)//2+j))&1:
            rows[i]|=1<<j;rows[j]|=1<<i
 return tuple(x for x in range(256)if all((x&a).bit_count()%2==0 for a in rows))
def loss(n,g):
 d,A,get,top=H.prepare(n)
 p=get(g);r=H.sj.ranks(p)
 live=np.where((r==3).all(1))[0]
 assert len(live)==20 and A[live].sum(0).max()==10
 from itertools import combinations
 L=np.loadtxt("c"+n,int)
 X=np.arange(2048);scores=A[live].sum(0)[X%1024]
 for i in live:
    R=[polrad(v)for v in p[i]]
    blocks=set()
    for h in combinations(range(8),6):
        w={0}
        for j in h:w={a^b for a in w for b in R[j]}
        if len(w)<=16:blocks.add(tuple(sorted(w)))
    a,b,c,j=L[i]
    z=H.par(X&a)+2*H.par(X&b)+4*H.par(X&c)
    u=[0]
    for t in np.flatnonzero(z==0):
        if t not in u:u+=[v^t for v in u]
    m=scores[np.array(u)^np.flatnonzero(z==j)[0]]
    vals=[]
    for w in blocks:
        co={min(a^x for a in w) for x in range(256)}
        assert len(w)==8
        R=[polrad(p0) for p0 in p[i]]
        def works(t,p0,R):
            if not all(x in w for x in R):return False
            for a in w:
                h=0
                for j in range(8):
                    for k in range(j):
                        if int(p0)>>(j*(j-1)//2+k)&1:
                            h^=(a>>j&t>>k&1)^(a>>k&t>>j&1)
                if h:return True
            return False
        spans=[]
        for t in co-{0}:
            if sum(works(t,p0,q) for p0,q in zip(p[i],R))>=6:
                s=m[np.arange(256)[None,:]^np.array(list(w)+[int(x)^t for x in w])[:,None]].sum(0)
                spans.append(int(s.max()))
        vals.append((len(spans),max(spans+[0])))
    assert vals==[(4,112)]

def post(n):
 d,A,get,top=H.prepare(n)
 mk=H.masks(n,d)
 X=np.arange(2048)
 _,r,*a=map(int,Path('gen'+n+'.in').read_text().split())
 T=sum(((X&m)==m).astype(int) for m in a[:r])%2
 data=json.loads(Path(__file__).with_name('mixed_b672.json').read_text())[n]
 pi=H.Pool(A,data['first'])
 pi2=H.Pool(A,data['mixed'])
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
    cap=live[0][1]
    if str(g) in data['vol']:
        j=data['vol'][str(g)]
        if n=='b22' and g==398332447230080:
            assert all((a<=38 and c<=640) or c<=544 for a,c in live)
            loss(n,g)
            cap=544
            tally['loss']+=1
        else:tally['volume']+=1
        assert 0<=j<len(A) and F.lib.two_vol(ptr(x[j]),cap)
        continue
    if g not in data['next']:
        key=F.compare(g,x,H.sj.ranks(x),d,top,mk,mu,cap)
        tally[key]+=1
        continue
    C=np.zeros((len(A),3),np.int32)
    F.lib.improve(len(A),ptr(x),ptr(mu),ptr(C))
    rest=[]
    for i in ids[:m]:
        a,c=int(b[i]),int(e[i])
        if (a,c) not in live:continue
        z=Y[i].copy()
        for j,(base,goal) in enumerate([(16,24),(24,28),(28,32)]):
            z[(z>=base)&(c<C[:,j])]=np.maximum(z[(z>=base)&(c<C[:,j])],goal)
        if z.max()>a or z.sum()>inc*a or pi2.certified(a,z):continue
        rest.append((a,c))
    if (33,672) in rest:
        assert n=='b23' and gram(n)==(2,7)
        assert scoreloss(n,g)[2]
        rest.remove((33,672))
    if rest:rows.append((g,rest))
    else:tally['mixed']+=1
 print(n,'remaining masks',len(rows),'remaining budgets',sum(len(v)for g,v in rows),
       'exclusions',dict(sorted(tally.items())),flush=True)
 if n=='b22':
    assert not rows
 else:
    listed=Path(__file__).with_name('b23_mixed672.txt').read_text().splitlines()
    assert [str(g)+' '+' '.join('%d:%d'%p for p in s)for g,s in rows]==listed

if __name__=='__main__':
 for n in sys.argv[1:]:post(n)
