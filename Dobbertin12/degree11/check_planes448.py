"""Exact shape, four-section and support comparisons. See planes448.md."""
from itertools import combinations
from functools import cache
from collections import Counter
from check_r10pairs import rank

from itertools import product
import numpy as np
def wh(f):
 a=f.copy()
 i=1
 while i<a.size:
  u=a.reshape(-1,2,i)
  x,y=u[:,0].copy(),u[:,1].copy()
  u[:,0]=x+y;u[:,1]=x-y
  i*=2
 return a
def shapes():
 for k in range(3):
  for p,b,r in product(range(4),repeat=3):
   if p<b or p+r>3:continue
   l=6-p-b-r
   if l>5-2*k:continue
   for s in range(b+1):yield k,l,p,b,r,s
def form(shape):
 k,l,p,b,r,s=shape
 w=np.arange(2048);x=w%8;y=w//8%8
 v=[(w>>i)&1 for i in range(11)]
 K=[v[p+i]^v[3+b+i] for i in range(r)]+v[p+r:3]+v[3+b+r:6]
 assert len(K)==l
 return ((x==0)*1+(y==0)+sum(v[6+2*i]*v[7+2*i] for i in range(k))+sum(v[6+2*k+i]*K[i] for i in range(l))+sum(v[i]*v[3+i] for i in range(s)))%2
def cap(shape):
 f=wh(1-2*form(shape))
 hs=np.cumsum(np.sort(abs(f))[::-1])
 a=np.arange(198,510,2)
 s=hs[1023+a//2]//128-32-a
 return s[0],a[s>=24].max(initial=0),s.max(), dict(zip(*np.unique(abs(f),return_counts=True)))
def bits(x):
 return [1<<i for i in range(11) if x>>i&1]
def basis(n):
 b=bits(n)[0]
 return [i^(b if i&n else 0) for i in bits(7-b)]+[0,b]
def polar(q,n,m):
 xn,yn=basis(n),basis(m)
 w=xn[:2]+[i<<3 for i in yn[:2]]+bits(2047-63)
 uv=[]
 for a,b in product(range(2),repeat=2):
  d=a*xn[-1]+8*b*yn[-1]
  P={1<<i|1<<j for i,j in combinations(range(9),2) if q[d]^q[d^w[i]]^q[d^w[j]]^q[d^w[i]^w[j]]}
  uv.append(P)
 return uv
def rks(U):
 return tuple(rank([sum(1<<(x^a) for a in p if x&a) for x in bits(511)])//2 for p in U)
def classes(sh):
 q=form(sh);h=Counter()
 for n,m in product(range(1,8),repeat=2):
  p=polar(q,n,m)
  r=rks(p)
  h[tuple(sorted(r))]+=1
 return h
def Avals():
 return [0,32,48,56,60]+list(range(64,378,2))
def zero(i,d):
 if d==0:return [0,0,0,8,20][i]
 if i==4:return {32:8,48:6,56:4}.get(d,0)
 return 0
def possible(i,a,d):
 if i==4:
  x,y=sorted((a,d))
  return (y in (92,108) or y>=112) if x==0 else (x+y>=124 or (x,y) in ((32,80),(32,88),(56,64)))
 return 256*(a+d)-a*d>=256*[0,0,32,64][i]
@cache
def table(r):
 # Minimum A at each pair of (c/2, clipped z), for four prescribed half-ranks.
 costs=np.full((190,81),999,dtype=int)
 for a in Avals():
  u=np.full(190,999,dtype=int);u[0]=0
  for i in r:
   v=np.full(190,999,dtype=int)
   for d in Avals():
    if possible(i,a,d):
     x=d//2
     v[x:]=np.minimum(v[x:],u[:190-x]+zero(i,d))
   u=v
  for z in range(81):
   j=(u<=z)&(costs[:,z]>a)
   costs[j,z]=a
 return costs
def filter1(sh):
 q=form(sh); hs=np.cumsum(np.sort(abs(wh(1-2*q)))[::-1])
 h=classes(sh)
 b0=sum(count*table(r) for r,count in h.items())
 b0=(b0+15)//16
 b=np.maximum(b0,np.maximum.reduce([table(r) for r in h]))
 d=197+(3*b+3)//4
 d+=d%2
 gap=hs[1023+np.minimum(1024,d//2)]-64*(64+2*d+3*np.arange(190)[:,None]+2*np.arange(81))
 x,y=np.where(gap[16:]>=0);x+=16
 return x*2,y,b[x,y],gap[x,y]
def label(sh):
 return ''.join(map(str,sh))

def check():
 kept={}
 initial=0
 for sh in shapes():
  h=abs(wh(1-2*form(sh)))
  assert np.sort(h)[::-1][1024]<=64
  assert np.sort(h)[::-1][:1024+229].sum()<128*(458+32+24)
  d1=cap(sh)[0]
  assert d1<=282
  if d1<24: continue
  initial+=1
  c,z,b,g=filter1(sh)
  if not len(c):continue
  print(label(sh),"rows",len(c),"min and max c",c.min(),c.max())
  kept[label(sh)]=sh
  if label(sh) in ('050010','131111','132101'):
   assert np.all(c==368)
  if label(sh)=='041101':
   cost=9528-30*b-27*c-36*z
   assert np.all((cost<0)|((c>=256)&(c<=290)&(b>=56)))
   assert np.all((cost<0)|(table((4,4,4,4))[c//2,z]>=56))
   q=form(sh)
   assert np.all(q[:1024]==q[1024:])
   H=abs(wh(1-2*q))
   assert set(H[:1024])=={64} and not np.any(H[1024:])
   for n,m in product((1,3,5,7),repeat=2):
    assert rks(polar(q,n,m))==(4,)*4
   assert [d for d in Avals() if d<68 and possible(4,56,d)]==[64]
   assert (9528-27*256)//30==87
   assert (9528-30*80)//27==264
   print("041101 maximum support allowance",9528-30*80-27*256)
 assert set(kept)=={'050010','051000','041101','131111','132101'}
 assert len(list(shapes()))==71 and initial==44
 print("71 shapes, 44 after spectral bound, 5 after plane comparison")
 return kept

if __name__=='__main__':
 check()
