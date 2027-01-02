"""Check the exceptional-position bounds in edge920.md."""
from collections import Counter
from functools import reduce
from itertools import combinations
from operator import xor

import numpy as np
from check_upper712 import rank, small_sets


def supports(b):
    # Each affine basis may be sent to the standard one. The Gram
    # bound gives 2(d+1) <= b+r with r<=4.
    for d in range((b-1).bit_length(), (b+4)//2):
        basis={0, *(1<<i for i in range(d))}
        for tail in combinations(sorted(set(range(1<<d))-basis), b-1-d):
            s=tuple(sorted(basis.union(tail)))
            if reduce(xor,s):
                continue
            r=rank([reduce(xor,(x for x in s if x>>i&1)) for i in range(d)])
            if r in (2,4):
                yield s,d,r


def transform(a):
    a=a.copy()
    n=1
    while n<a.shape[1]:
        p=a.reshape(-1,2,n)
        x,y=p[:,0,:].copy(),p[:,1,:].copy()
        p[:,0,:]=x+y
        p[:,1,:]=x-y
        n*=2
    return a


def compare(s,j,z,d):
    n=1<<d
    t=np.zeros((len(j),n),dtype=np.int64)
    t[:,s]=3
    for row,(J,Z) in enumerate(zip(j,z,strict=True)):
        t[row,list(J)]=2
        t[row,list(Z)]=4
    raw=transform(t)
    assert not np.any(raw%4)
    h=(raw//4)%4
    assert np.all(h[:,0]==1)
    psi=np.array([0,1,0,-1])[h]
    base=h*(4-h)

    def bound(mask):
        q=transform(psi*mask)
        p=np.where(t==2,q,np.where(t==0,np.maximum(q,0),0))
        return 3360*n+2048*(mask*base).sum(axis=1)-256*p.sum(axis=1)

    live=bound(1)<=7296*n
    count=int(live.sum())
    if count:
        assert len(s)==4
        for k in range(1,n):
            live &= bound(np.array([(i&k).bit_count()%2==0 for i in range(n)]))<=6272*n
        assert not np.any(live)
    return count


def run():
    for b,j0,z0 in [(4,2,1),(4,0,2),(8,0,3),(10,1,1)]:
        cnt=Counter()
        for s,d,r in supports(b):
            if b==4 and r!=2:
                continue
            key=(d,r)
            cnt[key,'support']+=1
            data={}
            if b==8:
                # Only the sum of Z matters modulo 4. A single representative
                # of that sum contributes the same residue, after adding 2.
                for t in range((1<<d)+1):
                    k=max(d,t.bit_length())
                    # Three formal points 0,0,t. Treating these as actual
                    # zeros would be unsound, so use a separate calculation.
                    n=1<<k
                    w=np.zeros((1,n),dtype=np.int64)
                    w[0,list(s)]=3
                    w[0,t]+=4
                    w[0,0]+=8
                    raw=transform(w)
                    assert not np.any(raw%4)
                    h=(raw//4)%4
                    assert h[0,0]==1
                    q=transform(np.array([0,1,0,-1])[h])
                    q[0,list(s)]=0
                    lhs=3360*n+2048*(h*(4-h)).sum()-256*np.maximum(q,0).sum()
                    assert lhs>7296*n
                    cnt[key,'lists']+=1
                continue
            for J,Z,k in small_sets(j0,z0,d=d,S=s):
                data.setdefault(k,[]).append((J,Z))
            for k,pairs in data.items():
                j,z=zip(*pairs)
                cnt[key,'lists']+=len(j)
                cnt[key,'perp']+=compare(s,j,z,k)
        for (d,r),kind in sorted(cnt):
            if kind=='support':
                print('b j z',b,j0,z0,'span rank',d,r,'supports lists perpendicular',
                      *(cnt[(d,r),i] for i in ('support','lists','perp')))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions')
    run()
