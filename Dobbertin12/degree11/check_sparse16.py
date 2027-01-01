"""Read the output of check_sparse16.cpp. Requires NumPy and check_bal10.py."""
import sys
from collections import Counter
import numpy as np
from check_bal10 import arrays, even, odd, comparison, verify, wh

def bounds():
    rows,obj,grp,sz=comparison()
    y=arrays([*even(),*odd(0),*odd(1)])
    P=y['X']*((y['v']-2)//16%2)+y['Z']*(y['l']//16%2)
    E=y['X']*((y['u']-2+8*y['h'])//16%2)
    C=y['Z']*((y['c']-2+8*y['j'])//16%2)
    rows.extend([(obj,0),(-E,-12),(-C,-12),(-y['j'],-292)])
    def bound(a,limit,den,terms):
        upper=verify((rows,a,grp,sz),(den,terms))//den
        print('upper bound',upper,'required below',limit)
        assert upper<limit
    bound(P,64,292864,[(1,1016),(3,1144),(6,15),(7,4128),(10,143),(15,129024),
                      (16,292864),(17,131072),(19,512512)])
    rows.append((P,0))
    bound(E,18,788480,[(1,1152),(3,1287),(6,8),(7,4604),(15,1335296),(16,398528),
                      (18,219648),(19,549120),(20,1499392)])
    bound(y['h'],537,36832,[(1,145),(3,153),(6,9),(15,176256),(16,33984),
                             (17,76736),(18,26112),(19,65280),(20,176704)])
    bound(-y['gb'],-20752,64,[(1,120),(3,135),(7,476),(15,138240),(16,40128),
                             (17,80384),(18,23040),(19,57600),(20,153344)])

def polar(points):
    A=np.array([[(x>>j)&1 for j in range(10)] for x in points])
    W=A.T@A%2
    assert W.trace()==0
    R=np.concatenate([W,np.eye(10,dtype=int)],axis=1)
    for i in range(10):
        j=i+np.nonzero(R[i:,i])[0][0]
        R[[i,j]]=R[[j,i]]
        for j in range(10):
            if i!=j and R[j,i]:R[j]^=R[i]
    return R[:,10:]

def mob(A):
    A=A.copy()
    for j in range(10):
        W=A.reshape((-1,2,1<<j))
        W[:,1]-=W[:,0]
    return A

bits=np.array([i.bit_count() for i in range(1024)])
x=np.arange(1024)
mon=((x[:,None]&x[None,:])==x[None,:]).astype(int)
def solve(A,b):
    n=A.shape[1]
    R=np.column_stack((A,b))
    for k in range(n):
        nz=np.nonzero(R[k:,k])[0]
        assert len(nz)
        j=k+nz[0]
        R[[k,j]]=R[[j,k]]
        for j in range(len(R)):
            if k!=j and R[j,k]:R[j]^=R[k]
    return None if R[n:,-1].any() else R[:n,-1]

def reconstruct(points):
    Q=polar(points)
    QM=[(1<<i)+(1<<j) for i in range(10) for j in range(i) if Q[i,j]]
    FA=np.zeros(1024,dtype=int)
    for i in QM:
        for j in QM:
            if i>j and not i&j:FA[i|j]^=1
    R=1-2*(mon[:,QM].sum(axis=1)%2)
    F=mon@FA%2
    E=np.zeros(1024,dtype=int)
    E[points]=1
    # The degree 4+d coefficient discrepancy is linear in the degree d unknown.
    for d in [3,2,1]:
        masks=x[bits==d]
        sel=bits>=4+d
        a=mob(R*(1-4*F)+8*E)
        assert (a[sel]%8==0).all()
        b=a[sel]//8%2
        z=x[FA>0]
        A=np.zeros((1024,len(masks)),dtype=int)
        for i,j in enumerate(masks):
            k=z[(z&j)==0]
            A[k|j,i]=1
        y=solve(A[sel],b)
        if y is None:return
        F^=mon[:,masks[y>0]].sum(axis=1)%2
    assert np.all(mob(R*(1-4*F)+8*E)[bits>=5]%16==0)
    return F

if __name__=='__main__':
    bounds()
    counts=Counter()
    survivors=[]
    for line in sys.stdin:
        n,*rows=map(int,line.split())
        counts[n]+=1
        d=n-11
        assert len(rows)==d
        assert all((r&((1<<d)-1))==1<<i for i,r in enumerate(rows))
        points=[0]+[1<<i for i in range(10)]+[r>>(d+1) for r in rows]
        assert len(set(points))==n
        F=reconstruct(points)
        if F is None:continue
        for D in [F,1-F]:
            if D.sum()>536:continue
            peak=int(sum(abs(wh(1-2*D))))
            assert peak<=20752
            survivors.append((n,int(D.sum()),peak))
    assert counts=={12:1,14:3,16:43}
    print('survivors before final correlation',sorted(survivors))
    assert sorted(survivors)==[(12,232,14816),(16,288,16416),(16,348,20752)]
