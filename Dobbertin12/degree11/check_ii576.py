"""Biased class II at w=584 and u=576. Uses NumPy 2."""
import numpy as np
from collections import Counter
from check_end584 import co


def wh(x):
    y=np.arange(len(x))
    return x@(1-2*(np.bitwise_count(y[:,None]&y).astype(int)%2))


x,B,q,d,L,E=co(2)
y=np.arange(64)
e=np.arange(16)
A=B[5]
R=q[0]^1
p=(e&3==0).astype(int)
r=(e>>2==0).astype(int)
assert np.array_equal(L,p^r)
assert np.all(B==A^L[:,None]*R^(p[:,None]*(y&1))^(r[:,None]*(y>>1&1))^L[:,None]^(e==0)[:,None])
assert A.sum()==8 and R.sum()==36 and (R*A).sum()==1
W=np.array([((y&a)==a).astype(int) for a in range(64) if a.bit_count()==2])
V=np.array([np.bitwise_count(y&a).astype(int)%2 for a in range(64)])
vals=Counter()
penalties=[]
penalties2=[]
for j in range(0,32768,512):
    T=(np.arange(j,j+512)[:,None]>>np.arange(15)&1)@W%2
    c=((1-2*(T^A))*(1-R))@(1-2*V).T
    low=(28-np.abs(c).max(1))//2
    vals.update(low.tolist())
    for a in np.flatnonzero(low==3):
        assert np.count_nonzero(np.abs(c[a])>10)==1
        f=T[a]^A^V[np.abs(c[a]).argmax()]
        X=np.outer(wh(1-L),wh(R*(1-2*f)))
        penalties.append(int(64*360-4*np.maximum(np.abs(X)-16,0).sum()))
        slope=3
        sign=1-2*L
        for mm in (L,1-L):
            H=(mm[:,None]==V[slope]).astype(int)
            word=H*sign[:,None]*(R*(1-2*f))
            X=wh(word.reshape(-1))
            penalties2.append(int(64*word.astype(bool).sum()-4*np.maximum(np.abs(X)-16,0).sum()))
print('Class II, u=576, minima and mask counts',sorted(vals.items()))
print('Minimum penalty at three', min(penalties))
assert min(vals)==3 and min(penalties)==10896
print('Minimum switched penalty', min(penalties2))
assert min(penalties2)==7216
