"""Exact integer check for wt(J)=256 in the degree-eleven rank-two case.

Uses Python 3 and NumPy. Run with assertions enabled.
All arithmetic is integer. See minimum11.md for the reductions.
"""
from collections import Counter, defaultdict
from functools import lru_cache, reduce
from operator import xor
import numpy as np

def parity(x):
    return int(x).bit_count() & 1

@lru_cache(None)
def points(B):
    """Increasing coefficient masks, in basis B."""
    return np.array([reduce(xor, (u for i,u in enumerate(B) if x>>i&1), 0)
                     for x in range(1<<len(B))], dtype=np.int64)

def basis(S):
    """Canonical greedy basis for a subspace S of the binary cube."""
    out = []
    for u in sorted(map(int,S)):
        if u and all((u^v)>u for v in out):
            out.append(u)
    assert len(S)==1<<len(out) and set(points(tuple(out)))==set(S)
    return tuple(out)

def kernels(n):
    all_bases = {()}
    for d in range(n):
        for B in list(all_bases):
            if len(B)!=d: continue
            for i in range(1,1<<n):
                if i not in points(B):
                    all_bases.add(basis(points(B+(i,))))
    assert len(all_bases)=={3:16,4:67,5:374}[n]
    return sorted(all_bases)

@lru_cache(None)
def hadamard(d):
    x=np.arange(1<<d)
    signs=np.array([1-2*parity(i) for i in x], dtype=np.int64)
    return signs[x[:,None]&x]

@lru_cache(None)
def quadratic_forms(d):
    x=np.arange(1<<d)
    factors=np.array([(x>>i)&(x>>j)&1 for i in range(d) for j in range(i)])
    if len(factors)==0:
        return np.zeros((1,len(x)),dtype=np.int64)
    mask=np.arange(1<<len(factors))
    return (((mask[:,None]>>np.arange(len(factors)))&1)@factors)%2

def profiles(m,B):
    n=m+2
    d=len(B)
    l=n-d
    x=np.arange(1<<n)
    T=(x&3)!=0
    Jbits=tuple(1<<i for i in list(range(2))[:3-m]+list(range(2,n)))
    J=((x & sum(Jbits))==sum(Jbits)).astype(np.int64)
    # Extend B by a coordinate complement. Q denotes the quadratic on B
    # lifted to be constant on this complement.
    E=B
    for i in range(n):
        if 1<<i not in points(E):
            E=E+(1<<i,)
    Q=quadratic_forms(d)[:,np.argsort(points(E)) % (1<<d)]
    F=J^Q
    cosets=np.array([points(B)^v for v in points(E[d:])])
    signs=(1-2*F)[:,cosets]
    # The sum over each coset of ker L, with all linear signs.
    active=abs((signs*T[cosets])@hadamard(d)).reshape(len(Q),-1)
    inactive=abs((signs*(~T[cosets]))@hadamard(d)).reshape(len(Q),-1)
    W0=np.max(inactive,axis=1)
    active=np.sort(active,axis=1)[:,::-1]
    # For the 8 translates of J and both choices of adding T, compute
    # half-ranks on the 7 hyperplane directions, before adding k pairs.
    planes=points(Jbits)
    ranks=np.zeros((len(Q),8,2,7),dtype=np.int64)
    for i,t in enumerate(planes):
        U=F^J[x^t]
        for j,h in enumerate(planes[1:]):
            C=basis([z for z in points(B) if not parity(z&h)])
            r=len(C)
            assert d-r in (0,1)
            for a in (0,1):
                values=U[:,points(C)]^(a*T[points(C)])
                peaks=np.max(abs((1-2*values)@hadamard(r)),axis=1)
                assert np.all((peaks&(peaks-1))==0) and np.all(peaks>0)
                log=np.array([int(u).bit_length()-1 for u in peaks])
                ranks[:,i,a,j]=n-1-r + r-log
    bounds=np.array([0,0,64,128,184,232])
    for k in range((11-n-l)//2+1):
        assert np.all((k+ranks>=0)&(k+ranks<=5))
        mass=bounds[k+ranks].sum(axis=(1,2,3))
        for i,row in enumerate(active):
            freqs=tuple(sorted(((int(q)*2048//(1<<(n+k)),int(c)<<(l+2*k))
                           for q,c in Counter(row).items() if q),reverse=True))
            assert sum(w*w*c for w,c in freqs)==2048*1536
            m0=256-1024*int(W0[i])//(1<<(n+k))
            assert m0%2==0
            yield (freqs,m0,int(mass[i])),(m,B,k,i)

def budget(key,minimum_a=0):
    # Use eighths of frequency slots, and multiply defects by 128.
    freqs,m0,L=key
    b=np.r_[0,64:512]
    D1=1792+12*b+896*(b==0)
    M8=8160+D1//4
    top=np.zeros_like(b)
    for w,c in freqs:
        used=np.clip(M8,0,8*c)
        top+=w*used
        M8-=used
    a=np.maximum(minimum_a,-((1024*b-16*L)//(896-b))-m0//2)
    D0=7*m0+12*a+16
    ok=(64*(D0+D1+256)<=top)
    return [(int(x),int(y)) for x,y in zip(a[ok],b[ok])]

def main():
    classes=defaultdict(list)
    for m in range(1,4):
        for B in kernels(m+2):
            for key,entry in profiles(m,B):
                classes[key].append(entry)
    print("Normal forms",sum(map(len,classes.values())),"profiles",len(classes))
    survivors={key:items for key,items in classes.items() if budget(key)}
    A=(((64,512),(32,1024)),240,20608)
    B=(((96,256),(32,768)),240,17472)
    assert set(survivors)=={A,B}
    assert sorted(survivors[A])==[(2,(2,),2,0),(3,(1,),1,0),(3,(2,),1,0),(3,(3,),1,0)]
    assert sorted(survivors[B])==[(3,(1,2),1,0),(3,(1,2),1,1)]
    assert not budget(A,32)
    assert min(a+b for a,b in budget(B,48))==199
    for key in (A,B):
        print("Profile",key,"cases",survivors[key])
    print("A fails with a >= 32. B requires a+b >= 199 with a >= 48.")

if __name__=='__main__':
    main()
