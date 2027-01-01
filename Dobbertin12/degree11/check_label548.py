"""Finite tables for the label cases at w=548, u=512."""
from itertools import combinations, permutations
from collections import Counter
import numpy as np

def bits(n):
    return np.arange(1<<n)[:,None]>>np.arange(n)&1

def pairs(x):
    return np.array([x[:,i]*x[:,j] for i,j in combinations(range(x.shape[1]),2)])

def affine(x):
    l = (bits(x.shape[1])@x.T)%2
    return np.vstack([l, 1^l])

e=bits(6)
E=affine(e)
L=1^(e.sum(1)//2%2)
delta=np.isin(e.sum(1),[1,4,6]).astype(int)
q=bits(15)@pairs(e)%2
def minima(w):
    return np.stack([((int(mask.sum())-abs(((1-2*w)*mask)@(1-2*E[:64]).T).max(1))//2)
                     for mask in (1-L,L)],1)
r=minima(q)
s=minima(q^delta)
assert ((r==0).all(1)).sum()==2
assert all((i,j)==(0,0) or (i>=6 and j>=6) or (i>=8 and j>=4) for i,j in r)
assert s[:,1].min()==3 and np.sum(s[:,1]==3)==112
assert np.array_equal(np.where(s[:,0]==1)[0], [0,32767])
assert s[1:-1,0].min()==5
for a in [E[k+j] for k in [1,3,7,15,31,63] for j in [0,64]]:
    if a.sum()!=32: continue
    count=int((L*a).sum())
    assert count in (12,16)
    if count==12:
        mask=(1-L)*a
        # Only the polar of L or zero can be affine on this intersection.
        costs=(20-abs(((1-2*q)*mask)@(1-2*E[:64]).T).max(1))//2
        assert np.all((costs==0)|(costs>=2)) and np.sum(costs==0)==64
print('Six-bit minima and quadratic restrictions verified')

y=bits(4)
Q=(y.sum(1)+1)//2%2
A=(y.sum(1)==0).astype(int)
f=A^(bits(6)@pairs(y)%2)[:,None,:]^affine(y)
C=f@np.array([1-Q,Q]).T
assert Counter(map(tuple,C.min(1)))==Counter({(1,2):30,(0,1):20,(0,3):12,(1,0):2})
allowed=set()
for g in range(64):
    m,n=C[g].min(0)
    if m+n==1:
        for r in np.where(C[g,:,0]==m)[0]:
            for s0 in np.where(C[g,:,1]==n)[0]:
                allowed.add(f[g,[r,s0]].tobytes())
orbit=set()
for perm in permutations(range(5)):
    yp=np.c_[y,y.sum(1)%2][:,perm[:4]]@(1<<np.arange(4))
    assert np.array_equal(Q[yp],Q) and np.array_equal(A[yp],A)
    for g,r,s0 in [(0,0,0),(0,17,0),(1,19,0)]:
        w=f[g,[r,s0]][:,yp]
        for t in (0,1):
            orbit.add((w^(t*np.array([Q,1-Q]))).tobytes())
assert orbit==allowed
print('Four-bit optimum pairs',len(orbit))
