"""Exhaustive phase and section comparison for the factor model at 592."""
from itertools import product
from functools import cache
from collections import Counter
import ctypes as ct, sys
import numpy as np
from check_planes448 import wh
from check_phase576 import bits
def dot(x,y):
 return ((x&y).bit_count()&1)
def pair(x,y):
 return dot(((x&21)<<1)|((x&42)>>1),y)
def edge(a,b):
 return sum(1<<(i*(i-1)//2+j)for i in range(10) for j in range(i) if ((a>>i&b>>j)^(b>>i&a>>j))&1)
edges=[(1<<i,1<<j)for i in range(6)for j in range(i)]
G0=sum(edge(x,y)for x,y in ((1,2),(4,8),(16,32)))
@cache
def mats(W):
 # Fix all rows of W pointwise, identify by the full six-bit polar.
 s=[0]
 for i in range(14):s+=[x^1<<i for x in s]
 gens=[]
 for a in range(1,64):
  if any(pair(a,w)for w in W):continue
  def f(x):return x^pair(a,x)*a
  v=[0]
  for x,y in edges[:-1]:
   h=edge(f(x),f(y))
   if h>>14:h^=G0
   v+=[z^h for z in v]
  gens.append(v)
 seen=set()
 reps=[]
 for g in s:
  if g in seen:continue
  reps.append(sum(edge(x<<4,y<<4) for j,(x,y)in enumerate(edges) if g>>j&1))
  q=[g];seen.add(g)
  for a in q:
   for h in gens:
    z=h[a]
    if z not in seen:q.append(z);seen.add(z)
 assert len(seen)==1<<14
 return reps
def bases(d,mark):
 if d==0:
  yield ()
  return
 for r in range(d//2+1):
  if d-r>3:continue
  V=[1<<i for i in range(2*r)]+[1<<(2*i)for i in range(r,d-r)]
  if not mark or r:yield tuple(V)
  if mark and r and d>2*r:yield tuple([V[-1]]+V[:-1])
  if mark and not r:yield tuple(V)
def shapes():
 # x,u,y span the first 3,1,6 coordinates. p is the last.
 for xp,yp in product(range(2),repeat=2):
  for k in range(4-xp):
   for W in bases(k+yp,yp):
    P=W[0]*16 if yp else 0
    A=sum(edge(1<<(j+xp),16*w) for j,w in enumerate(W[yp:]))
    for pu in range(2-yp):
     for xu in range(1+(not pu and xp+k<3)):
      V=xp+8*pu+P
      H=A^(edge(8,1<<(xp+k))if xu else 0)
      for g in mats(W):yield V,H^g

x=np.arange(2048)
y=x>>4&63
a=x&7
u=x>>3&1
Z=((y&21)&(y>>1))
T=(a==7)^u*(np.bitwise_count(Z).astype(int)&1)
assert T.sum()==592
def cuts():
 for n in range(1,8):
  l=(np.bitwise_count(a&n).astype(int)&1)^dot(7,n)^1
  label=l+2*u
  t=bits(n)[0]
  V=[w^dot(w,n)*t for w in bits(2047-8-t)]
  assert len(V)==9
  yield (label,V)
cuts=list(cuts())
def pol(f,V,p):
 return [sum(int(f[p]^f[p^j]^f[p^i]^f[p^i^j])<<k for k,j in enumerate(V)) for i in V]
Y=np.array([[*V,*sum([pol(T,V,np.flatnonzero(l==i)[0]) for i in range(4)],[])] for l,V in cuts],np.int32)
ed=np.array([(((x&((1<<i)|(1<<j)))==((1<<i)|(1<<j)))).astype(int) for i in range(10)for j in range(i)])
def word(v,g):
 return T^(((x>>10)&np.bitwise_count(x&v)).astype(int))^ed[[j for j in range(45)if g>>j&1]].sum(0)%2
def budgets(f,unused):
 hs=np.cumsum(np.sort(abs(f))[::-1])
 d=np.arange(260,700,2)
 # d0≥260+3b/4 as 7·592/16=259
 t=hs[1023+d//2]//32-128-4*d
 assert np.all(np.diff(t)<=0) and t[-1]<144
 if t[0]<144:return
 if unused and np.max(abs(f))==64 and (f!=0).sum()==1024:
  b=np.arange(0,220,2)
  t=np.minimum(880-3*b,(7008-30*b)//9)
 else:b=(4*(d-260))//3
 return b[t>=144],t[t>=144]
def forms(v,g,f):
 X=np.zeros((7,65),np.int32)
 V=np.array([v],np.int32)
 # Compute ranks by combining the four Fourier coefficients.
 r=[]
 for n in range(1,8):
  h=f[n^x]*(1-2*(1^dot(7,n)))
  r+=[[int(2048//np.max(abs((f+e*h)+s*(f+e*h)[x^8]))).bit_length()-1 for s in [1,-1]for e in [1,-1]]]
 R=np.array(r,np.int32)
 lib.forms(7,0,10,ct.c_uint64(g),ct.c_void_p(Y.ctypes.data),ct.c_void_p(V.ctypes.data),ct.c_void_p(R.ctypes.data),ct.c_void_p(X.ctypes.data))
 return X,R
def scan():
 c0,c1,c2=0,0,0
 cnt=Counter()
 for v,g in shapes():
  cnt[(v&1,int(v>=16))]+=1
  c0+=1
  q=word(v,g);f=wh(1-2*q)
  budget=budgets(f,v==0)
  if not budget:continue
  c1+=1
  b,c=budget
  X,R=forms(v,g,f)
  l=np.minimum.accumulate(X,axis=1)
  m=np.array([2*np.searchsorted(-z,-c)for z in l])
  m[m>=130]=999
  a=np.maximum(np.max(m,0),(np.sum(m,0)+3)//4)
  ok=b>=a
  if not ok.any():continue
  c2+=1
  assert np.max(b[ok])<=93
  assert v==8 and set(abs(f))=={0,64}
  assert sorted(tuple(sorted(z))for z in R)==[(3,3,3,3)]*3+[(3,3,4,4)]*4
 print('Counts grouped by occurrence of xp,yp',sorted(cnt.items()))
 print('Total, spectral, section',c0,c1,c2)
 assert (c0,c1,c2)==(17835,17627,13)
if __name__=='__main__':
 lib=ct.CDLL(sys.argv[1])
 scan()
