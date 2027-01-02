"""Class III at w=584, u=512 when M depends only on labels. NumPy 2."""
import numpy as np
from check_end584 import co
x,B,q,d,L,E=co(3)
y=np.arange(64)
A=B[5]
R=q[0]
V=np.array([np.bitwise_count(y&a).astype(int)%2 for a in range(64)])
def ht(X):
    n=X.shape[-1]
    t=np.arange(n)
    return X@(1-2*np.bitwise_count(t[:,None]&t).astype(int)%4)
def pen(word):
    X=ht(ht(word).swapaxes(-1,-2))
    return 64*np.abs(word).sum(axis=(-1,-2))-4*np.maximum(np.abs(X)-16,0).sum(axis=(-1,-2))
W=np.array([((y&a)==a).astype(int) for a in range(64) if a.bit_count()==2])
from collections import Counter
C=Counter()
penal=[]
for j in range(0,32768,512):
    T=(np.arange(j,j+512)[:,None]>>np.arange(15)&1)@W%2
    c=((1-2*(T^A))*(1-R))@(1-2*V).T
    z=((1-2*(T^A))*R)@(1-2*V).T
    low=(28-np.abs(c).max(1))//2
    high=(36-np.abs(z).max(1))//2
    C.update(zip(low.tolist(),high.tolist()))
    for a in np.flatnonzero(low+high<=10):
        if high[a]>3:assert all(((28-np.abs(c[a]))//2>=low[a]+4)|((28-np.abs(c[a]))//2==low[a]))
        if low[a]>1:assert all(((36-np.abs(z[a]))//2>=high[a]+4)|((36-np.abs(z[a]))//2==high[a]))
        else: assert sorted(np.abs(c[a]))[-2]<=6
        i1=np.flatnonzero((36-np.abs(z[a]))//2==high[a])
        i0=np.flatnonzero((28-np.abs(c[a]))//2==low[a])
        assert len(i1)==1
        if len(i0)>1: assert high[a]==3
        if high[a]==3: assert sorted(np.abs(z[a]))[-2]<=10
        for i in i0:
            f=T[a]^A^V[i]^(c[a,i]<0)
            h=T[a]^A^V[i1[0]]^(z[a,i1[0]]<0)
            al=np.array([((np.bitwise_count(np.arange(16)&m).astype(int)&1)^b) for m in range(1,16) for b in (0,1)])
            al=al[(al^L).sum(1)==6]
            U=(1-L[None,:,None])*((1-al[:,:,None])*R*(1-2*f)+al[:,:,None]*(1-R)*(1-2*h))
            penal.append(pen(U).min())
            if low[a]==7: assert all(pen(U*(1-2*ee[:,None])).min()>1728 for ee in np.eye(16,dtype=int))
assert min(penal)==8496 and min(a+b for a,b in C)==10
assert min(a for a,b in C)==1 and min(b for a,b in C)==3
fits=sorted((a,b,n) for (a,b),n in C.items() if a+b<=11)
assert fits==[(1,9,2),(3,7,54),(5,5,54),(7,3,6)]
print("Class III label-only at u=512",fits,"least penalty",min(penal))
