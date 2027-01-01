"""Integer comparisons for typeii512.md, requiring check_planes448.py."""
from itertools import combinations, product
from collections import Counter
from functools import cache
import numpy as np
from check_planes448 import table

w=np.arange(2048)
v=np.array([(w>>i)&1 for i in range(11)],dtype=np.int32)
a,b,u,d,c,z=v[:6]
T=a*b*z^a*u*c^b*u*d
M=np.array([[(i&j).bit_count()%2 for j in range(64)] for i in range(64)],dtype=np.int32)


def planes():
    found=[]
    for i,j in combinations(range(1,64),2):
        if i^j<j: continue
        g=M[i]*2+M[j]
        h=np.array([T[:64][g==r].sum() for r in range(4)])
        if min(h)>0: continue
        assert sorted(h.tolist()) in ([0,4,4,8],[0,4,6,6])
        found.append((i,j,int(max(h)),g==h.argmin()))
    return found


def subspaces(l):
    # Extend by the least point outside the present span in the target space.
    def rec(s,b):
        if len(b)==l:
            yield tuple(b)
            return
        for x in range(b[-1]+1 if b else 1,64):
            t=[u^x for u in s]
            if min(t)==x: yield from rec(s+t,b+[x])
    yield from rec([0],[])


pairs=list(combinations(range(6),2))
quad=[v[i]*v[j] for i,j in pairs]


def contractions():
    for i in range(6):
        g=T[:64]^T[np.arange(64)^(1<<i)]
        yield sum(int(g[(1<<j)|(1<<k)])<<r for r,(j,k) in enumerate(pairs))


@cache
def free(q):
    p={}
    def add(y):
        while y:
            j=y.bit_length()-1
            if j not in p:
                p[j]=y
                return True
            y^=p[j]
        return False
    for y in contractions(): add(y)
    for m,j in product(q,range(6)):
        add(sum(1<<i for i,(a,b) in enumerate(pairs)
                if (j==a and (m>>b)&1) or (j==b and (m>>a)&1)))
    return [i for i in range(15) if add(1<<i)]


def forms():
    for k in range(3):
        for l in range(max(0,3-2*k),6-2*k):
            for qs in subspaces(l):
                ind=free(qs)
                for r in range(1<<len(ind)):
                    yield k,qs,tuple(j for i,j in enumerate(ind) if r>>i&1)


def phase(sh):
    k,qs,pp=sh
    Q=T.copy()
    for i in range(k): Q^=v[6+2*i]*v[7+2*i]
    for i,m in enumerate(qs): Q^=v[6+2*k+i]*np.tile(M[m],32)
    for i in pp: Q^=quad[i]
    return Q


def transform(x):
    x=x.copy()
    i=1
    while i<x.shape[-1]:
        t=x.reshape(-1,2,i)
        a,b=t[:,0].copy(),t[:,1].copy()
        t[:,0]=a+b
        t[:,1]=a-b
        i*=2
    return x


def profiles(shapes,cuts):
    # Each 9-flat restriction transform is a signed average over four
    # frequencies, and has nonzero magnitudes 512/2^j at polar rank 2j.
    for start in range(0,len(shapes),128):
        rows=shapes[start:start+128]
        Q=np.array([phase(sh) for sh in rows])
        W=transform(1-2*Q)
        large=np.sort(abs(W),axis=1)[:,::-1]
        assert np.all(large[:,1024]<=64)
        s=large[:,:1137].sum(axis=1)-128*(32+226)
        assert s.max()<=254*128
        ok=np.flatnonzero(s>=36*128)
        if not len(ok): continue
        W=W[ok]
        ranks=[]
        for i,j,_,_ in cuts:
            a=W+W[:,w^i]
            b=W-W[:,w^i]
            g=a[:,w^j]
            h=b[:,w^j]
            peak=np.stack([abs(t).max(axis=1) for t in (a+g,a-g,b+h,b-h)],axis=1)
            assert np.all((peak>=128)&(peak<=2048)&((peak&(peak-1))==0))
            ranks.append([tuple(sorted(12-int(p).bit_length() for p in row)) for row in peak])
        for r,t in enumerate(ok):
            spec=tuple(sorted((int(x),n) for x,n in Counter(large[t]).items()))
            types=[(o,ls[r]) for (_,_,o,_),ls in zip(cuts,ranks)]
            high=[g for (_,_,_,g),(_,j) in zip(cuts,types) if j==(4,)*4]
            peak=max(sum(high,np.zeros(64,dtype=int)))
            yield (spec,tuple(sorted(Counter(types).items()))),(rows[t],int(peak))


@cache
def scores(spec):
    vals=np.array([x for x,n in spec[::-1] for _ in range(n)])
    hh=np.cumsum(vals)
    c=2*np.arange(190)[:,None]
    z=np.arange(81)
    d1=3*c+4*z
    lim=np.full((190,81),-1,dtype=int)
    # Even d0, and d1 >= 36. The cap at 226 and the slope bound 3/4
    # imply d0 <= 226 + (254-36)*4/3 < 518.
    for d in range(226,518,2):
        lim[(128*(4*d+128+d1)<=4*hh[1023+d//2])&(c>=48)]=(d-225)*4//3
    return lim


def basic(key):
    spec,counts=key
    U=scores(spec)
    a=[table(r) for (h,r),n in counts]
    b1=(sum(table(r)*n for (h,r),n in counts if h==8)+2)//3
    b2=(sum(table(r)*n for (h,r),n in counts if h==6)+5)//6
    return U,np.maximum.reduce(a+[b1,b2])


def verify():
    cuts=planes()
    assert len(cuts)==22
    for h,num,peak in [(8,6,3),(6,16,6)]:
        incidence=[g for _,_,n,g in cuts if n==h]
        assert len(incidence)==num and max(np.sum(incidence,axis=0))==peak
    assert np.array_equal(np.any([g for _,_,_,g in cuts],axis=0),T[:64]==0)
    shapes=list(forms())
    buckets={}
    for key,record in profiles(shapes,cuts):
        buckets.setdefault(key,[]).append(record)
    totals=(len(shapes),sum(map(len,buckets.values())),len(buckets))
    print('Type II phases, spectral survivors, profiles',totals)
    assert totals==(9917,7881,83)
    results={}
    for key,records in buckets.items():
        U,b=basic(key)
        c,z=np.where(U>=b)
        if not len(c): continue
        n=len(records)
        spec,counts=key
        assert spec==((0,1024),(64,1024))
        print('Group of',n,'phases',counts,'c range',2*min(c),2*max(c),'maximum b',U[c,z].max())
        results[n]=U,b
        if n==42:
            assert dict(counts)[(6,(4,4,4,4))]==8
            assert max(o for _,o in records)==4
            assert table((4,)*4)[c,z].min()==56 and U[c,z].max()==84
            assert 8*56>4*84
        else:
            assert n==7 and all(r==(3,)*4 for (_,r),_ in counts)
            for sh,_ in records:
                q=phase(sh)
                assert np.array_equal(q[:1024],q[1024:])
                assert np.all(abs(transform(1-2*q[:1024]))==32)
    assert set(results)=={7,42}
    U,b=results[7]
    c=2*np.arange(190)[:,None]
    z=np.arange(81)
    U=np.minimum(U,(8408-27*c-36*z)//30)
    bounds=[(48,100,208),(128,168,165),(192,214,107),(256,310,49)]
    covered=np.zeros_like(b,dtype=bool)
    for lo,hi,top in bounds:
        mask=(U>=b)&(c>=lo)&(c<=hi)
        assert U[mask].max()==top
        assert np.broadcast_to(c,U.shape)[mask].min()==lo
        assert np.broadcast_to(c,U.shape)[mask].max()==hi
        covered |= mask
    assert np.array_equal(covered,U>=b)
    print('Pair moment ranges (min c, max c, max b)',bounds)
    assert 8408-27*304<40*15
    # With E=0 a quadratic of weight r has r<=2b. Its distance to T
    # is >=256, so its extra cost is at least 2304-4r.
    margins=[]
    for r in (0,256,384):
        need=np.maximum(b,r//2)
        mask=U>=need
        gap=8408-30*need-28*c-36*z-(2304-4*r)
        margins.append(int(gap[mask].max()))
    print('Maximum remaining allowance by quadratic weight',margins)
    assert max(margins)<0


if __name__=='__main__':
    verify()
