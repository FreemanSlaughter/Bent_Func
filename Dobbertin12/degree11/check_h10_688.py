"""The ten-coordinate models at minimum 288. See h10_688.md."""
from collections import Counter
from functools import cache
from itertools import combinations
from pathlib import Path
import ctypes as ct
import sys

import numpy as np
from check_high640 import rank,par,anf,wh

X=np.arange(1024)
Q=np.array([(X>>i&X>>j&1) for i in range(10) for j in range(i)],np.int16)


def labels(v):
    b=v&-v
    z=X[(X&b)==0]
    z^=-par(z&v)&b
    return z,z^b


def top(f):
    return [y for y in anf(f) if y.bit_count()==3]


def pack(a):
    return sum(1<<k for k in a)


def wedge_rank(a):
    return rank([pack(m|b for m in a if not m&b) for b in (1<<j for j in range(9))])


def support(a):
    return rank([pack(m^b for m in a if m&b) for b in (1<<j for j in range(9))])


def odd_floor(a):
    h=0
    for i,j in combinations(a,2):
        if not i&j:h^=1<<(i|j)
    assert h and wedge_rank(a)==9
    return 8 if wedge_rank([i for i in range(512) if h>>i&1])==3 else 10


def verify_fiber(T,m):
    """The H=0 puncturing and the odd parities for model 12."""
    H=T[:128]
    assert np.array_equal(T,H[X%128]^(X>=896))
    zero=np.flatnonzero(H==0)
    assert len(zero)==92
    y=zero
    S=sum(((y&v)==v).astype(int) for v in m)
    indicator=sum(((X[:128]&v)==v).astype(int) for v in (9,18,36))%2
    assert not (H&indicator).any()
    assert (S//2*indicator[zero]).sum()%2==1
    assert max(abs(wh(H)[1:]))==8
    one=np.flatnonzero(H)
    assert rank([pack(int(k) for k in np.flatnonzero((one&a)==a))
                 for a in range(128) if a.bit_count()<=2])==28
    piv={}
    def reduce_bits(u):
        for i in sorted(piv,reverse=True):
            if u>>i&1:u^=piv[i]
        return u
    for j,d in enumerate((1,8,29,63,91)):
        for a in range(128):
            if a.bit_count()==j:
                b=reduce_bits(pack(int(k) for k in np.flatnonzero((y&a)==a)))
                if b:piv[b.bit_length()-1]=b
        assert len(piv)==d
        if j==3:
            seen=set()
            for size in range(3):
                for group in combinations(range(92),size):
                    z=reduce_bits(pack(group))
                    assert z not in seen
                    seen.add(z)
            # All cubic restrictions have even weight.
            assert all(u.bit_count()%2==0 for u in piv.values())
    assert min((par(y&v)==e).sum() for v in range(1,128) for e in (0,1))>=42


def volume(V):
    return par(X&V[0])&par(X&V[1])&par(X&V[2]) if V else X&0


def four_volumes(i,T):
    """Only one possible decomposition into four volumes for 10, none for 11."""
    a=top(T)
    factors=[(16,44),(17,32),(18,36),(19,40)]
    small=[]
    for h in range(1,1024):
        rows=[]
        for j in (1<<k for k in range(10)):
            u=0
            for m in a:
                if m&j:
                    z=m^j
                    while z:
                        b=z&-z
                        if b&h:u^=m^j^b
                        z^=b
            rows.append(u)
        if rank(rows)<=2:
            p,q=factors[len(small)]
            assert set(rows)<={0,p,q,p^q} and rank(rows)==2
            small.append(h)
    assert small==[64,128,256,512]
    V=[pair+(h,) for pair,h in zip(factors,small)]
    residual=pack(top(T^np.bitwise_xor.reduce([volume(b) for b in V])))
    choices=[pack(top(volume(pair+(1<<k,)))) for pair in factors for k in range(6)]
    assert rank(choices)==16
    if i==11:
        assert rank(choices+[residual])==17
        return []
    assert not residual
    return [(52,V[0],V[j]) for j in range(1,4)]


def cases(i,T,m):
    if i==12:
        verify_fiber(T,m)
        return []
    for v in range(1,1024):
        z,w=labels(v)
        a=top(T[z])
        assert support(a)>=8 and wedge_rank(a)==9
        for y in (z,w):
            assert T[y].sum()<=200
            if i==10 and T[y].sum()==200:
                assert np.sort(abs(wh(1-2*T[y])))[-16:].sum()<1024
    out=four_volumes(i,T)
    for row in Path(f'fl{i}').read_text().splitlines():
        a,b,c,t,w=map(int,row.split())
        out.append((w,(a,b,c),()))
    return sorted(out)


@cache
def shifts(v,A,B):
    """Transverse translations modulo the common radical of the indicated volumes."""
    z,w=labels(v)
    L=A+B
    bits=sum(par(X&a)<<i for i,a in enumerate(L))
    h=w[np.unique(bits[w],return_index=True)[1]]
    P=volume(A)^volume(B)
    return P[z]^P[z[None,:]^h[:,None]]


def dist(q):
    return int(256-max(abs(wh(1-2*q)))//2)


def run(i):
    M=ct.CDLL('./moment.so')
    M.moment_floor.argtypes=[ct.c_uint64]
    d,n,*a=map(int,Path(f'genn{i}.in').read_text().split())
    assert d==10
    m=a[:n]
    M.init_moments((ct.c_int*n)(*m),n)
    T=sum(((X&k)==k).astype(int) for k in m)%2
    E=cases(i,T,m)
    print(i,'nonzero derivative candidates',dict(sorted(Counter(w for w,_,_ in E).items())),flush=True)
    @cache
    def cost(v):
        return odd_floor(top(T[labels(v)[0]]))
    cnt=post=cap=extra=0
    for line in Path(f'left{i}').read_text().splitlines():
        g,h,l=map(int,line.split())
        l=max(l,3*M.moment_floor(g))
        if l>h:continue
        cnt+=1
        v=g>>45
        assert v
        q=T^np.bitwise_xor.reduce(Q[(g>>np.arange(45)&1)>0],axis=0)
        z,w=labels(v)
        H=np.cumsum(np.sort(abs(wh(1-2*np.r_[q,q^par(X&v)])))[::-1])
        D=np.arange(314 if i==12 else 306,1002,2)
        e=np.minimum(h,H[1023+D//2]//32-128-4*D)
        assert e[-1]<l and np.all(np.diff(e)<=0)
        if e[0]<l:continue
        post+=1
        bmax=int(4*(D[e>=l].max()-302)//3)&~1
        cap=max(cap,bmax)
        assert bmax<=(42 if i==12 else 60 if i==10 else 58)
        assert e[0]<720
        r=min(dist(q[z]),dist(q[w]))
        assert 3*(r+2*cost(v))>e[0]
        for b,A,B in E:
            if b>bmax:break
            lo=2*((1208+3*b+7)//8)
            budget=min(h,int(H[1023+lo//2]//32-128-4*lo))
            # If v is outside the volume span, there is a shift with zero derivative.
            F=shifts(v,A,B)
            outside=len(F)==2**(len(A)+len(B))
            if outside and 3*r>budget:continue
            extra+=1
            bonus=2*cost(v) if not B and not outside else 0
            for y in (z,w):
                assert any(3*(dist(q[y]^p)+bonus)>budget for p in F),(i,v,g,b,A,B)
    print(i,'moment',cnt,'after b floor',post,'largest b',cap,'translation tests',extra,'left',0,flush=True)


if __name__=='__main__':
    run(int(sys.argv[1]))
