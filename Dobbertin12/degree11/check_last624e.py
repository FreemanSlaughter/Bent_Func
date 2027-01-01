"""Last 39 records of model E. See last624e.md. Run after check_nine624e.py."""
from functools import cache
from itertools import combinations
from pathlib import Path
from collections import Counter
import json
import sys
import numpy as np
from check_r10pairs import rank
from check_planes448 import wh
import check_nine624e as E

@cache
def rows(p):
    t=[0]*8
    for a,(i,j) in enumerate(zip(*np.tril_indices(8,-1))):
        if p>>a&1:
            t[i]|=1<<int(j)
            t[j]|=1<<int(i)
    return t

@cache
def rad(p):
    return tuple(x for x in range(1,256) if all((x&row).bit_count()%2==0 for row in rows(p)))

def nonzero(p,Y):
    for y in Y:
        q=sum(1<<i for i,t in enumerate(rows(p)) if (y&t).bit_count()%2)
        if any((q&t).bit_count()%2 for t in Y):
            return True
    return False

def counts(p):
    R=list(map(rad,map(int,p)))
    assert all(len(l)==3 for l in R)
    a=max(Counter(R).values())
    h=5
    for j in (6,7,8):
        for ix in combinations(range(8),j):
            Y=sum((R[i] for i in ix),())
            d=rank(Y)
            if d>4:continue
            if d==4 and any(not nonzero(int(p[i]),Y) for i in ix):continue
            break
        else:break
        h=j
    return a,h

def strengthen(r,p,y,e,v,vv):
    T=(r==3).all(1)
    a,h=np.array([counts(q) for q in p[T]]).T
    # Floors when the odd weight is below 256.
    floor=np.select([e[None,:]>=3*(256-8*h[:,None]),
                     e[None,:]>=3*(224-12*a[:,None]),
                     e[None,:]>=576],[16,24,28],default=32)
    # For higher costs only require a positive weight on cuts with a coupled bit.
    masks=[z for z in [v,vv,v^vv] if z]
    assert masks
    M=sum(np.all(np.bitwise_count(E.U[:,:6]&z)%2==0,1).astype(int) for z in masks)
    floor[:,e>=768]=16*(M[T,None]>0)
    y[T]=np.maximum(y[T],floor)

def run(path):
    L=list(E.cuts(E.model()))
    E.setup(L)
    certs=iter(json.loads(Path(__file__).with_name('last624e.json').read_text()))
    cnt=0
    # The cubic part in the nine core variables has no linear factor.
    top=(7,56,448,73)
    for m in range(1,512):
        terms=Counter(t|(1<<i) for t in top for i in range(9) if m>>i&1 and not t>>i&1)
        assert any(k%2 for k in terms.values())
    n=0
    for line in Path(path).read_text().splitlines():
        idx,u,g,k,v,vv,lo,hi=map(int,line.split())
        assert k==0 and vv!=0 and v!=0 and v!=vv
        p=E.pol(g,k,(v,vv))
        r=E.sj.ranks(p)
        sig=tuple(sorted(((int(x)//16,int(m)) for x,m in Counter(abs(wh(1-2*E.phase(g,k,(v,vv))))).items() if x),reverse=True))
        b,e=E.bound(sig)
        ok=(e>=max(600 if u==1062 else 480,lo))&(e<=hi)
        b,e=b[ok],e[ok]
        y=np.array([E.J(int(h))[e-144] for h in (9**r).sum(1)])
        lim=(b>=y.max(0))&(27*b>=E.w@y)
        b,e,y=b[lim],e[lim],y[:,lim]
        assert max(e)<=hi<=801 and np.all(np.diff(b)>=0)
        strengthen(r,p,y,e,v,vv)
        old=None
        for j in range(len(b)-1,-1,-1):
            if old is not None and (old==y[:,j]).all():continue
            old=y[:,j]
            # Largest b at this floor vector.
            if max(old)>b[j] or E.w@old>27*b[j]:continue
            a=np.zeros(127,dtype=np.int64)
            for i,num in next(certs):
                assert 0<=i<127 and 0<num<10**9
                a[i]=num
            cnt+=1
            assert a@old - 4*np.maximum(0,a@E.A-10**5).sum()>10**5*b[j]
        n+=1
    assert (n,cnt)==(39,69) and next(certs,None) is None
    print('Class E final records and certificates',n,cnt)

if __name__=='__main__':run(sys.argv[1])
