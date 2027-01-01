"""Biased class II at w=584 and u=512. Uses NumPy 2."""
import numpy as np
from collections import Counter
from check_end584 import co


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
assert max(int(((V[i]==a)*(V[j]==b)*A).sum()) for i in range(1,64) for j in range(i+1,64)for a in range(2)for b in range(2))==5
bases=[]
for j in range(0,32768,512):
 T=(np.arange(j,j+512)[:,None]>>np.arange(15)&1)@W%2
 Z=np.stack([((1-2*(T^A))*v)@(1-2*V).T for v in [1-R,R]],1)
 val=(np.array([28,36])[None,:,None]-abs(Z))//2
 for h in range(512):
    t=tuple(map(int,val[h].min(1)));vals[t]+=1
    if sum(t)>12:continue
    assert t in ((7,1),(3,5))
    words=[]
    for b in range(2):
        z=val[h,b]
        assert min(z[z>t[b]])>=t[b]+6
        if t==(7,1) and b==1:assert min(z[z>1])>=15
        if t==(7,1) and b==0:
            ms=np.flatnonzero(z==7)
            assert len({int(i^j) for i in ms for j in ms if i<j})==28
        F=[]
        for m in np.flatnonzero(z==t[b]):
            F.append(T[h]^A^V[m]^int(Z[h,b,m]<0))
        assert len(F)==(8 if t==(7,1) and b==0 else 1)
        words.append(F)
    bases.append((t,words))
assert min(a for a,b in vals)==3 and min(b for a,b in vals)==1
assert sorted((a,b,c) for (a,b),c in vals.items() if a+b<=12)==[(3,5,112),(7,1,2)]
print('Level minima with sum at most twelve',[(a,b,vals[a,b]) for a,b in [(3,5),(7,1)]])

def pen(z):
 a=z.reshape(-1,1024).copy()
 for i in range(10):
    u=a.reshape(len(a),-1,2,1<<i)
    b=u[:,:,0].copy()
    u[:,:,0]+=u[:,:,1]
    u[:,:,1]=b-u[:,:,1]
 return 64*(z!=0).sum((1,2))-4*np.maximum(abs(a)-16,0).sum(1)
a=(e&1)[:,None]
U=R^a
X=[]
for t,(f,g) in bases:
 for b in f:
    for c in f:
        for k in (range(1,8) if any(c^b) else [0]):
            X.append(np.where(a,g[0],np.where(V[2*k,:16,None],c,b)))
X=1-2*np.array(X)
# Alpha is the low bit. Translation preserving it clears all linear
# coefficients of m0 except the one paired to alpha.
for switched in [False,True]:
 best=100000
 for c in range(4):
    m0=((e>>1&e&1)^(e>>2&e>>3&1)^(c&1)^((c>>1)&(e>>1)))[:,None]
    for s in (range(1,64) if switched else [0]):
        m=m0^V[s]
        n=int((U^m).sum())
        if n!=496:continue
        f=pen(X*U*(1-m)*(1-2*m0))
        best=min(best,int(f.min()))
 print('Switched',switched,'minimum penalty',best,flush=True)
 assert best==(5328 if switched else 4448)
# Higher bias, m=640. With no slope deviations the same words suffice.
def penalty640(F):
   z=[]
   for c in range(4):
      m0=((e>>1&e&1)^(e>>2&e>>3&1)^(c&1)^((c>>1)&(e>>1)))[:,None]
      if m0.sum()!=10 or (U^m0).sum()!=528:continue
      z.append(pen(F*U*(1-m0)*(1-2*m0)).min())
   return int(min(z))
base=penalty640(X)
print('n=528, m=640, minimum penalty at 64',base,flush=True)
assert base==5200
from itertools import combinations
m640=100000
for t,(f,g) in bases:
 if t!=(7,1):continue
 for i,j,k in combinations(range(8),3):
    z=f[i]^f[j]^f[k]
    w=int((z*(1-R)).sum())
    if w>14:z=1-z
    if (z*(1-R)).sum()!=13:continue
    # Choose any identification of the four points with F2^2. All
    # 24 permutations are affine. Enumerate every affine surjection.
    F=np.array([f[i],f[j],f[k],z])
    indexes=np.array([(V[2*u,:16]+2*V[2*v,:16])^r for u in range(1,8)for v in range(1,8)if u!=v for r in range(4)])
    G=1-2*np.where(a,g[0],F[indexes])
    m640=min(m640,penalty640(G))
print('n=528, m=640, minimum penalty at 76',m640)
assert m640==5056
