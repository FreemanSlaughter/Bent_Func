"""Retest the surviving boundary masks using support moments."""
import ctypes as ct
from collections import Counter
from functools import cache
from pathlib import Path
import sys
import numpy as np

import check_high656hi as H
import check_finish656 as F
from gram_b672 import gram
from top_b688 import SPECIAL


# Possible weights on a seven-flat and an eight-flat where T vanishes.
W7=(0,8,12,14)+tuple(range(16,129,2))
W8=(0,16,24,28,30)+tuple(range(32,257,2))
PAIRS=(((0,10),(1,11),(2,12)),((3,7),(4,8),(5,9)),((13,14),(15,16),(17,18)))

@cache
def tpair(p,M,l,r):
    for q in W7:
        if q>M:break
        for a in W7:
            if a>p:break
            if p-a in W7 and l<=a+q<=M and r<=p-a+q<=M:
                return q
    return 1000

def layout(j):
    if j in (6,9):return 6,PAIRS
    assert j in (19,20)
    return 3,(((0,4),(1,5),(2,6)),((7,8),(9,10),(11,12)))

def fan(y,b,j,bmin):
    i,pairs=layout(j)
    lo=int(y[i])
    for p in W8:
        M=b-bmin
        if not lo<=p<=M:continue
        groups=[[tpair(p,M,int(y[i]),int(y[j]))for i,j in group] for group in pairs]
        if 2*p+sum(sum(v)for v in groups)<=2*b and p//2+sum(max(v)for v in groups)<=M:
            return True
    return False

def verify_fan(A,j):
    i,pairs=layout(j)
    center=A[i]
    groups=[]
    for z in pairs:
        B=[]
        for i,j in z:
            assert np.array_equal(A[i]^A[j],center)
            B.append(A[i]*(1-center))
        x=sum(B)
        assert set(np.unique(x))=={0,2}
        groups.append(x>0)
    assert sum(groups).max()==1


def projection(f,q,b,e):
    # Return an upper allowance for e at each value of b. Applicable when p=512.
    h=H.wh(f//32%2)
    ix=np.flatnonzero(h)
    assert len(ix)==4 and (abs(h[ix])==512).all()
    y=(((1-2*q)[np.arange(2048)[:,None]^ix]*np.sign(h[ix]))<0).sum(1)
    variance=int((y*(4-y)).sum()//4)
    D=(1208+3*b+7)//8*2
    return np.minimum(e,(229376-448*D-variance)//128)


H.W,H.BASIC,H.START=688,301,302
lib=ct.CDLL('./moment.so')
lib.init_moments.argtypes=[ct.POINTER(ct.c_int),ct.c_int]
lib.init_moments.restype=None
lib.moment_floor.argtypes=[ct.c_uint64]
F.lib=ct.CDLL('./direct.so')
F.lib.setup()

def partners(p):
    a=np.ascontiguousarray(p,np.int32)
    return divmod(F.lib.partners(ct.c_void_p(a.ctypes.data)),10)

H.countcached=partners

def post(j):
    n='b'+str(j)
    d,A,get,top=H.prepare(n)
    if j==9:verify_fan(A,j)
    _,u,*a=map(int,Path('gen'+n+'.in').read_text().split())
    lib.init_moments((ct.c_int*u)(*a[:u]),u)
    r,h=gram(n)
    bmin=2*h-r if r else 2*(h+1) if h else 0
    X=np.arange(2048)
    T=sum(((X&m)==m).astype(int) for m in a[:u])%2
    inc=int(A.sum(0).max())
    tally=Counter()
    R=np.array([(X>>i)&(X>>l)&1 for i in range(11) for l in range(i)],dtype=np.int16)
    mk=H.masks(n,d)
    @cache
    def slope(z):
        return H.slopes(d,z<<(d*(d-1)//2),top,mk)
    keep=[]
    slack=-999
    endpoint=[]
    for line in Path('left'+n).read_text().splitlines():
        g,hi,lo=map(int,line.split())
        lo=max(lo,3*lib.moment_floor(g))
        slack=max(slack,hi-lo)
        if hi<lo:
            tally['moment']+=1
            continue
        f=abs(H.wh(1-2*((T+((g>>np.arange(55))&1).astype(np.int16)@R)%2)))
        profile=tuple(sorted(Counter(map(int,f[f!=0]//16)).items(),reverse=True))
        b,e=H.budget((profile,False))
        if j in (24,25):
            idx=8 if j==24 else 14  # D=318 or 330
            if len(e)>idx and e[idx]>=lo:
                endpoint.append((g,int(e[idx]),lo))
        b=b//2*2
        ok=(e>=max(lo,240 if r else 144))&(e<=hi)&(b>=bmin)
        if not ok.any():
            tally['outside']+=1
            continue
        b,e=b[ok],e[ok]
        x=get(g)
        rr=H.sj.ranks(x)
        Y=np.array([H.E.J(int(t))[e-144] for t in (9**rr).sum(1)])
        ok=(Y.max(0)+bmin<=b)&(Y.sum(0)<=inc*b)
        if not ok.any():
            tally['outside']+=1
            continue
        b,e=b[ok],e[ok]
        assert e.max()<768
        mu=slope(g>>(d*(d-1)//2))
        Y=H.floors(x,rr,e,mu)
        ok=(Y.max(0)+bmin<=b)&(Y.sum(0)<=inc*b)
        if not ok.any():
            tally['ranks']+=1
            continue
        b,e=b[ok],e[ok]
        if any(mu) or j==0:
            try:
                code=F.compare(g,x,rr,d,top,mk,mu,int(e[0]))
                tally[code]+=1
                continue
            except AssertionError as err:
                if err.args!=((g,int(e[0])),):
                    raise
        if not f[0]%32 and (f//32%2).sum()==512:
            q=((T+((g>>np.arange(55))&1).astype(np.int16)@R)%2)
            e=projection(f,q,b,e)
            ok=e>=lo
            if not ok.any():
                tally['project']+=1
                continue
            b,e=b[ok],e[ok]
            Y=H.floors(x,rr,e,mu)
            ok=(Y.max(0)+bmin<=b)&(Y.sum(0)<=inc*b)
            if not ok.any():
                tally['project']+=1
                continue
            b,e=b[ok],e[ok]
        if j==9:
            Y=H.floors(x,rr,e,mu)
            ok=[fan(y,int(m),j,bmin)for m,y in zip(b,Y.T)]
            if not any(ok):
                tally['fan']+=1
                continue
            b,e=b[ok],e[ok]
        keep.append((g,int(b[-1]),int(e[0])))
    if j==24:assert endpoint==[(SPECIAL,637,636)],endpoint
    if j==25:assert not endpoint
    return tally,keep,slack

def test10(y,b):
    y=list(map(int,y));b=int(b)
    M=b-18
    for p in W8:
        if not y[3]<=p<=M:continue
        ts1=[tpair(p,M,y[i],y[i+4]) for i in [0,1,2]]
        if p+sum(ts1)//2>b:continue
        for q in W8:
            if not y[10]<=q<=M:continue
            ts2=[tpair(q,M,y[i],y[i+4]) for i in [7,8,9]]
            if max(p,q)+sum(ts1+ts2)//2>b:continue
            h=max((p+q+y[14])//2,(p+q+sum(y[14:])+3)//4,max(p,q,*y[14:]))
            if h+sum(ts1+ts2)//2>b or max(ts1)+max(ts2)+(h+1)//2>M:continue
            return True
    return False
def ptr(a):
    return ct.c_void_p(a.ctypes.data)

def postbulk(j):
    n='b'+str(j)
    d,A,get,top=H.prepare(n)
    if j in (6,19):verify_fan(A,j)
    if j==10:
        B,C=A[3],A[10]
        assert np.array_equal(B^C,A[14])
        center=A[[3,10,14,15,16,17,18]].sum(0)
        assert set(np.unique(center))=={0,4}
        O=[]
        for idx,H0 in [(0,B),(7,C)]:
            assert all(np.array_equal(A[i]^A[i+4],H0)for i in range(idx,idx+3))
            v=A[idx:idx+3].sum(0)*(1-H0)
            assert set(np.unique(v))=={0,2} and not (v*center).any()
            O.append(v)
        assert not (O[0]*O[1]).any()
    _,u,*a=map(int,Path('gen'+n+'.in').read_text().split())
    lib.init_moments((ct.c_int*u)(*a[:u]),u)
    r,h=gram(n)
    bmin=2*h-r if r else 2*(h+1) if h else 0
    X=np.arange(2048)
    T=sum(((X&m)==m).astype(int) for m in a[:u])%2
    inc=int(A.sum(0).max())
    tally=Counter()
    R=np.array([(X>>i)&(X>>l)&1 for i in range(11) for l in range(i)],dtype=np.int16)
    mk=H.masks(n,d)
    @cache
    def slope(z):
        return np.array(H.slopes(d,z<<(d*(d-1)//2),top,mk),np.int32)
    keep=[]
    slack=-999
    steps=np.arange(302,1002,2)
    ordinary=(steps-302)*4//6*2
    for line in Path('left'+n).read_text().splitlines():
        g,hi,lo=map(int,line.split())
        lo=max(lo,3*lib.moment_floor(g))
        slack=max(slack,hi-lo)
        if hi<lo:
            tally['moment']+=1
            continue
        q=(T+((g>>np.arange(55))&1).astype(np.int16)@R)%2
        f=abs(H.wh(1-2*q))
        if d==10 and g<(1<<45) and np.count_nonzero(f==64)==1024:
            b=np.arange(0,180,2)
            e=np.minimum(hi,np.minimum(712-3*b,(5328-30*b)//9))
        else:
            b=ordinary
            e=np.cumsum(np.sort(f)[::-1])[1023+steps//2]//32-128-4*steps
            e=np.where(e<=hi,e,-1)
            if f[0]%32==0 and (f//32%2).sum()==512:
                e=projection(f,q,b,e)
        ok=(e>=max(lo,240 if r else 144))&(b>=bmin)
        if not ok.any():
            tally['outside']+=1
            continue
        b,e=b[ok].astype(np.int32),e[ok].astype(np.int32)
        assert len(e)<240 and e.max()<768 and (np.diff(e)<=0).all()
        x=np.ascontiguousarray(get(g),np.int32)
        mu=slope(g>>(d*(d-1)//2))
        Y=np.empty((len(e),len(A)),np.int32)
        ix=np.empty(len(e),np.int32)
        m=F.lib.refine(ptr(x),ptr(mu),len(A),ptr(b),ptr(e),len(b),inc,ptr(QF),ptr(Y),ptr(ix))
        if m<=0:
            tally['direct' if m<0 else 'ranks']+=1
            continue
        ids=ix[:m]
        valid=ids[Y[ids].max(1)+bmin<=b[ids]]
        if not len(valid):
            tally['outside']+=1
            continue
        if j in (6,19):
            valid=[i for i in valid if fan(Y[i],int(b[i]),j,bmin)]
            if not valid:
                tally['fan']+=1
                continue
        if j==10:
            valid=[i for i in valid if test10(Y[i],b[i])]
            if not valid:
                tally['fan']+=1
                continue
        keep.append((g,int(b[valid[-1]]),int(e[valid[0]])))
    return tally,keep,slack


def verify(j):
    here=Path(__file__).resolve().parent
    rows=(here/'b688_checks.txt').read_text().splitlines()[1:]
    row,=[list(map(int,s.split()))for s in rows if int(s.split()[0])==j]
    tally,keep,slack=postbulk(j)if row[2]else post(j)
    print('b'+str(j),slack,tally,'remaining',len(keep),flush=True)
    assert sum(tally.values())+len(keep)==row[6]
    codes=('moment','outside','ranks','direct','stationary','volumes','project','fan')
    assert [tally[k]for k in codes]+[len(keep),slack]==row[7:]
    held=(here/'b688_remaining.txt').read_text().splitlines()
    assert keep==[tuple(map(int,s.split()[1:]))for s in held if int(s.split()[0])==j]

if __name__=='__main__':
    assert __debug__
    from itertools import combinations_with_replacement
    QF=np.zeros((59049,768),dtype=np.int32)
    for p in combinations_with_replacement(range(5),8):
        k=sum(9**i for i in p)
        QF[k,144:]=H.E.J(k)[:624]
    for j in map(int,sys.argv[1:]):
        verify(j)
