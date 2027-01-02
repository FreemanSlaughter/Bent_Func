"""Small exceptional sets for the even phase at weight 904."""
from collections import Counter,defaultdict
import numpy as np
from check_edge920 import supports, transform
from check_upper712 import small_sets

if not __debug__:
    raise RuntimeError('Assertions required')


def bound(S,ls,d,z):
    # Retain only the XOR of the z zero positions.
    n = 1<<d
    t = np.zeros((len(ls),n),dtype=np.int64)
    t[:,S] = 3
    for i,(J,p) in enumerate(ls):
        t[i,list(J)] = 2
        t[i,p] += 4
    w = transform(t)+4*(z-1)
    assert not np.any(w%2)
    h = (w//2)%8
    assert np.all(h%2==1) and np.all(h[:,0]==1)
    q = transform(4-h)
    cap = np.where(t%4==2,q,np.where(t%4==0,np.maximum(q,0),0))
    if len(S)==4:
        # The derivative on the plane of S is constant zero on every coset.
        for offset in range(4,n,4):
            a = q[:,offset:offset+4]
            must = (t[:,offset:offset+4]%4==2)
            odd = ((must | (a>0)).sum(axis=1)%2==1)
            cost = np.where(must,10**6,abs(a)).min(axis=1)
            cap[:,offset] -= odd*cost
    return (13440*n+2048*np.sum(h*(8-h),axis=1)-512*cap.sum(axis=1))//n


def run():
    for D,b,j,z in [(400,4,1,1),(404,4,1,5),(404,4,3,4),(404,4,5,3),(404,6,0,4),(404,6,2,3),(404,8,1,2),(404,10,0,1)]:
        assert 4*D==7*904//4+3*b+2*j+4*z
        data = defaultdict(list)
        for S,d,r in supports(b):
            for J,_,u in small_sets(j,0,S=S,d=d):
                for p in range((1<<u)+1):
                    if z==1 and p in S+J:
                        continue
                    data[S,r,max(u,p.bit_length())].append((J,p))
        stats=Counter()
        for (S,r,d),ls in data.items():
            a = bound(S,ls,d,z)
            stats[r,'total']+=len(a)
            stats[r,'live']+=int((a<=28928).sum())
        assert all(v==0 for (r,key),v in stats.items() if key=="live" and j!=5)
        if j==5:
            assert stats[2,"live"]==180
        print(D,b,j,z,dict(stats))
if __name__=='__main__':
    run()
