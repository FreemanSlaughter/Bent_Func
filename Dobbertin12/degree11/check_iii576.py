"""Both biases in class III at 584, u=576. Uses NumPy 2."""
import numpy as np
from itertools import product
from collections import Counter
from check_end584 import co
from check_bal10 import wh

x,B,q0,d,L,E=co(3)
y=np.arange(64)
A=B[5]
R=q0[0]
assert np.array_equal(B,A^L[:,None]*(R^(y&1))^(np.arange(16)==0)[:,None])
assert A.sum()==10 and R.sum()==36 and (R*A).sum()==9
V=np.array([np.bitwise_count(y&a).astype(int)%2 for a in range(64)])


def ht(X):
    t=np.arange(X.shape[-1])
    return X@(1-2*(np.bitwise_count(t[:,None]&t).astype(int)%2))


def pen(word):
    X=ht(ht(word).swapaxes(-1,-2))
    return 64*np.abs(word).sum(axis=(-1,-2))-4*np.maximum(np.abs(X)-16,0).sum(axis=(-1,-2))


W=np.array([((y&a)==a).astype(int) for a in range(64) if a.bit_count()==2])
C=Counter()
penal=[]
for j in range(0,32768,512):
    T=(np.arange(j,j+512)[:,None]>>np.arange(15)&1)@W%2
    c=((1-2*(T^A))*(1-R))@(1-2*V).T
    low=(28-np.abs(c).max(1))//2
    C.update(low.tolist())
    for a in np.flatnonzero(low==3):
        assert np.count_nonzero(np.abs(c[a])>10)==1
        f=T[a]^A^V[np.abs(c[a]).argmax()]
        penal.append(pen((1-L[:,None])*R*(1-2*f)))
print('Class III minima',sorted(C.items()),'minimum penalty at three',min(penal))
assert min(penal)==9856 and C[1]==2 and min(C)==1
assert np.all(np.abs(((V[1:]^A)*(1-R)).sum(1)-14)<=3)
assert np.all(((V[1:]*(1-R)).sum(1)>=12)&((V[1:]*(1-R)).sum(1)<=16))


# One-label flips and switched signs.
flips=1-2*np.eye(16,dtype=int)[:,:,None]
assert pen((1-L[:,None])*R*(1-2*A)*flips).min()==9088
for m in [L,1-L]:
    U=(1-(m[:,None]^V[1:,None,:]))*R*(1-2*L[:,None])*(1-2*A)
    val=min(pen(U).min(),min(pen(U*i).min() for i in flips))
    print('Switched minimum penalty',val)
    assert val>=5552


# Local even-side inequalities and simultaneous spectral comparisons.
for q,h,M in product(range(2),repeat=3):
    for a,b in product(range(-18,19,2),repeat=2):
        if (a-2*q-4*h)%8 or (b-2*q-4*(h^M))%8: continue
        D=(b-a-4*M)//8%2
        lhs=512+136*q-a*a-b*b+4*q*(1-M)*(1-2*h)*(a+b)
        assert lhs>=(M*(112*(1-q)+224*q*(h^1^D))+(1-M)*(144*q+224*(1-q)*h))
j=((y&1)+2*((y&3)==2))*3+((y&12)!=0).astype(int)+((y&48)!=0).astype(int)
I=9*L[:,None]+j
for m,vec in [(L,[-10,-3,-4,-4,-4,4,-4,-4,4,4,1,-2,0,-2,-4,0,-2,-4]),
              (1-L,[-10,-4,-4,-6,-4,4,-6,-4,4,4,0,-2,-2,-2,-4,-2,-2,-4])]:
    q=m[:,None]^R
    g=8*(1-m[:,None])*R*(1-2*A)
    f=np.array(vec,dtype=int)[I]*(1-2*int(m[0]!=L[0]))
    base=224*16+112*((1-q)*m[:,None]).sum()+144*(q*(1-m[:,None])).sum()-136*q.sum()+2048
    z=np.full(q.shape,10**8,dtype=int)
    for a,b in product(range(-17,18,2),repeat=2):
        ok=((a-1+2*q-4*B)%8==0)&((b-1+2*q-4*(B^L[:,None]))%8==0)
        z[ok]=np.minimum(z[ok],2*(510-a*a-b*b)-f[ok]*(a+b))
    assert z.max()<10**8
    excess=2*base+z.sum()-np.maximum(abs(wh(g.flatten())),abs(wh(f.flatten()))).sum()
    print('n',q.sum(),'doubled excess',excess)
    assert excess>0
