"""Degree-nine weight 576, class I. Supply I.out on the command line."""
import numpy as np
from functools import cache
from collections import Counter
from itertools import combinations, product
from check_r10pairs import rank,sq
from check_planes448 import wh, possible, Avals
import check_nine576j as small
import sys
x=np.arange(256)
T=((x&1)*((x>>2&x>>3&1)^(x>>4&x>>5&1)))^((x>>1&1)*((x>>2&x>>3&1)^(x>>6&x>>7&1)))
assert T.sum()==72
W=[0,32,48,56,60]+list(range(64,130,2))
C=np.arange(48,384,2)
def data(path):
 for line in open(path):
  a,b,c=line.split(':')
  k,g,*v=map(int,a.split())
  f=tuple(tuple(map(int,word.split('.')))for word in b.split())
  t=tuple(tuple(map(int,l))for l in c.split())
  assert len(t)==1
  yield f,k,g,tuple(v)
@cache
def budget(f):
 hs=np.cumsum([16*x for x,n in f for i in range(n)]+[0]*2048)
 d=np.arange(254,1002,2)
 v=hs[1023+d//2]*4//128-128-4*d
 assert np.all(np.diff(v)<=0) and v[-1]<0 and v[0]<3*384
 return (4*(254+2*(np.searchsorted(-v,-3*C,side='right')-1)-253))//3
def cuts():
 H=wh(T)
 for b,h in small.spaces(3,256):
  if wh(H[h]).min()>0:continue
  U=[i for i in range(256) if all(not(i&j).bit_count()%2 for j in b)]
  cs=list(small.cosets(U,256))
  zs=[g for g in cs if not any(T[g])]
  basis=[]
  for i in U:
   if i not in small.span(basis):basis.append(i)
  assert len(basis)==5
  if sum(i%4==0 for g in zs for i in g)==8:
   assert len(zs)==1
   yield tuple(basis)+(256,512,1024),[g[0]for g in cs],zs[0]
H=list(cuts())
D=np.array([b for a,b,c in H])
U=np.array([a for a,b,c in H])
assert len(H)==216
R=np.bincount([j for a,b,c in H for j in c],minlength=256)
assert np.all(R[::4]==27) and R.max()==48
I,J=np.tril_indices(8,-1)
Z0=D[:,:,None]
Z1=U[:,None,:]^Z0
Z2=(U[:,None,I]^U[:,None,J])^Z0
def pols(q):
 t=q[Z1]
 return (t[:,:,I]^t[:,:,J]^q[Z2]^q[Z0]).dot(1<<np.arange(28))
def word(k,g,v):
 t=np.arange(2048)
 q=T[t%256].copy()
 for j,(a,c)in enumerate(zip(I,J)):
  if g>>j&1:q^=t>>a&t>>c&1
 for j,u in enumerate(v):q^=(np.bitwise_count(t&u).astype(int)&(t>>(8+2*k+j))&1)
 if k:q^=t>>8&t>>9&1
 return q
def rk(g,j,m=9):
 return rank([sum(1<<(x|y) for y in g if not x&y)for x in range(1,1<<m)if x.bit_count()==j])
def pol9(q):
 row=[]
 for t in range(4):
  P={(1<<j)|(1<<k) for j,k in combinations(range(9),2) if q[t]^q[t^(4<<j)]^q[t^(4<<k)]^q[t^(4<<k)^(4<<j)]}
  row.append(P)
 return row
def blist(h):return [1<<i for i in range(10)if h>>i&1]
@cache
def floorI(h):
 M=np.array([h//9**i%9 for i in range(5)])@small.mn
 assert M[-1]==0
 return np.array(small.weights)[(M[:,None]<=C).argmax(0)]
def cutfloor(H):
 return [[int(x),int(y)]for x,y in zip(*np.unique(H,return_counts=True))]
def bfloor(H):
 a=cutfloor(H)
 return np.max([floorI(i)for i,j in a],axis=0)
def bs(H):
 a=cutfloor(H)
 return sum(floorI(i)*j for i,j in a)
@cache
def alt(t,D):
 r=np.array(D);lo=384
 for i in range(4):
  for y in [0,32,48,56,60,64]:
   if 4*y>=lo:break
   result=0
   for j in range(4):
    if i==j:continue
    k,l=set(range(4))-{i,j}
    w=next(a for a in W if a>=y and 256*(y+a)-y*a>=256*r[i,j])
    z=min(a+next(b for b in W if b>=y and 256*(y+b)-y*b>=256*r[i,l] and 256*(a+b)-a*b>=256*r[k,l])for a in W if a>=y and 256*(y+a)-y*a>=256*r[i,k])
    result=max(result,w+z+y)
   lo=min(lo,result)
 return lo

def floor9(P,F):
 M=np.zeros((4,4),int)
 for a,b in combinations(range(4),2):
  v=F[a]^F[b]
  if not v:continue
  t=2*(1+rk(v,1)+rk(v,2))
  M[a,b]=M[b,a]=next(w for w in [32,48,56,60,*range(64,256,2)]if w>=t)
 assert M.max()<=92
 return alt(None,tuple(map(tuple,M)))
def hr(P):
 return rank([sum(x^j for x in P if x&j) for j in [1<<i for i in range(9)]])//2
@cache
def pairfloor(t):
 return np.array([sum(next(u for u in W if possible(h,A,u))for h in t)for A in W])
def run():
 kept=[]
 stats=Counter()
 for i,(f,k,g,v) in enumerate(data(sys.argv[1])):
  stats[0]+=1
  b=budget(f)
  if 2*k+len(v)<3 and f==((4,1024),):
   b=np.minimum(b,(7288-27*C)//30)
  q=word(k,g,v)
  P=pol9(q);F=list(map(sq,P))
  t=tuple(hr(h)for h in P)
  req=pairfloor(t)
  A=np.array(W)[:,None]
  ok=(A<=b)&(req[:,None]<=C)
  if not ok.any():continue
  stats[1]+=1
  h=np.sum(9**small.ranks(pols(q)),axis=1)
  S=bs(h)
  ok&=(S+21*A<=48*b)&(bfloor(h)<=b)
  if not ok.any():continue
  stats[2]+=1
  cap=floor9(P,F)
  ok&=C>=cap
  if not ok.any():continue
  stats[3]+=1
  active=[(a,C[z].min().item(),C[z].max().item())for a,z in zip(W,ok)if z.any()]
  assert t==(3,3,3,3) and k==0 and set(small.span(v))&{1,2,3}
  for a,lo,hi in active:
   if a==0:assert 256<=lo<=hi<=268
   else:
    stats[4]+=1
    assert v==(1,2) and 128<=lo<=hi<=134
    assert all(rk(a^b,1)==7 for a,b in combinations(F,2))
    assert all(not any(x&448 for x in h) for h in P)
    assert all(2*(1+rk(a^b,1)+rk(a^b,2))>=48 for a,b in combinations(F,2))
  print(k,v,g,active,flush=True)
  kept.append(i)
 print('I',stats)
 assert [stats[i] for i in range(5)]==[5794,4548,2165,20,3]
if __name__=='__main__':run()
