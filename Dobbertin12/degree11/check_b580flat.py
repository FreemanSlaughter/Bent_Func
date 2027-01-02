from check_b572 import gram,wt,y,p,T
from check_balanced580 import setup
from itertools import combinations,product
from collections import Counter
from check_r10pairs import rank
import numpy as np
def two(cls):
 if cls=='A':
  t=(y&15)*2+(wt(y&15)&1)*32+(y>>4)*64
  X=t^np.array([1022,63,0,961])[:,None]
  l=p(y&15)+p(y>>4)
  Q=l%2
  P=1-p(y>>4)%2
 else:
  u=y^14
  t=(u&1)*7+(u>>1)*8
  X=t^np.array([6,3,5,0])[:,None]
  l=2-p(y&15)+p(y>>4&3)+p(y>>6)
  Q=1-l%2;P=0*y
 A=np.isin(l,[0,1,4]).astype(int)
 B,r,d,_,lab,_=setup(cls)
 B=B[X];q0=(1-r[X])//2
 assert np.all(lab[X]==np.arange(4)[:,None])
 L=lab[X]==3
 s=1 if cls=='A' else -(1-2*(X%2))
 E=(r[X]*d[X]==-7).astype(int)^(r[X]*(d[X]-4*L*s)==-7).astype(int)
 E[3]=((r[X]*d[X]==-7)|(r[X]*(d[X]-4*L*s)==-7))[3]
 assert E.sum()==5
 return X,B,q0,Q,A,P,L,E
from check_planes448 import wh
import sys
from pathlib import Path
def info(cls):
 X,B,q0,Q,A,P,L,E=two(cls)
 assert len(set(X.flat))==1024 and Q.sum()==120 and np.all(abs(wh(1-2*Q))==16)
 assert gram(E[3])==5
 e=np.arange(4)[:,None]
 assert np.array_equal(q0,Q^(e==(2 if cls=='A' else 3)))
 assert np.array_equal(B,A^((e%2)*P)^L*q0^(L*(1-X%2) if cls=='B' else 0))
 F=wt(y[:,None]&y)%2
 costs=[256,256];totals=[256,256]
 for i,j in combinations(range(1,256),2):
  if i^j<j:continue
  for a,b in product((0,1),repeat=2):
   h=(F[i]^a)*(F[j]^b)
   for z in range(2):
    cost=h@(1-B[z]);costs[z]=min(costs[z],int(cost))
    if cost<=46:totals[z]=min(totals[z],int(cost)+gram(E[3]^(h*B[3])))
 assert min(totals)>=36
 print(cls,"six-flat minima",costs,"with Gram",totals)
def normals():
 for mode,cls in enumerate("AB"):
  info(cls)
  X,B,q0,Q,A,P,L,E=two(cls)
  forms=wt(y[:,None]&y)%2
  hist=Counter()
  poss=set()
  if mode:
   for i in [1,2,4,8,15]:
    for j in [16,64]:poss.add((i,j,2*j))
   for i in [1,2,3]:
    poss.add((16,32,i*64));poss.add((i*16,64,128))
  for m,c,a,b,g,x0,x1 in np.loadtxt(path/'cub.log',int):
   if m!=mode:continue
   u=[(forms[a]^(i&1))*(forms[b]^(i>>1&1))*(forms[g]^(i>>2)) for i in range(8)]
   best=100;lo=[min(h@(1-b)for h in u) for b in B]
   assert sum(lo[:3])==c
   options=[list((v,h)for h in u if (v:=h@(1-b))<=49-c+mi)for mi,b in zip(lo[:3],B[:3])]
   for (v,t),(w,u),(r,h) in product(*options):
    vv=v+w+r+gram(E[3]^(B[3]*(t^u^h)))
    best=min(best,vv)
   hist[int(c),int(best)]+=1
   if best<=49:
    assert best>=37
    poss.remove((a,b,g))
  assert not poss
  print(cls,"cubic minima",dict(hist))
if __name__=='__main__':
 path=Path(sys.argv[1])
 if sys.argv[2]=="config":
  X,B,q0,Q,A,P,L,E=two('B')
  with open(path/'cfg','w') as f:
   for a,b,c in [(1,16,32),(16,64,128)]:
    code=(wt(y&a)%2)+2*(wt(y&b)%2)+4*(wt(y&c)%2)
    g=A^(code==np.bincount(code[A==1]).argmax())
    print(*g,file=f);print(*Q,file=f)
  sys.exit(0)
 normals()
 records=np.loadtxt(path/'sol',int)
 assert len(records)==4
 X,B,q0,Q,A,P,L,E=two('B')
 def quad(g):
  z=0*y
  for i in range(6):
   for j in range(i):
    if g&1:z^=(y>>i)&(y>>j)&1
    g>>=1
  return z
 best=10**8
 for z,(a,b,c) in enumerate([(1,16,32),(16,64,128)]):
  code=(wt(y&a)%2)+2*(wt(y&b)%2)+4*(wt(y&c)%2)
  h=A^(code==np.bincount(code[A==1]).argmax())
  v0=1^(y>=64) if z==0 else quad(63)^(wt(y&15)%2)^1
  K=h^v0
  assert K[Q==0].sum()==10
  for idx,w,g,i,j,k,l,d in records:
   if idx!=z:continue
   assert w==10
   b0=h^quad(g)^(wt(np.array([i,j,k,l])[y>>6]&y)%2)^(d>>(y>>6)&1)
   assert np.array_equal(K,b0) or np.array_equal(K^Q,b0)
  mins=100000
  for m in range(1,8):
   v=(wt(code&m)%2)
   for ε in range(16):
    if ε.bit_count()%2==0:continue
    M=v^(ε>>np.arange(4)[:,None]&1)
    if (M^Q).sum()!=528:continue
    for i in range(8):
     D=(code==i)
     if M[0,D].any():continue
     U=Q*(1-M)*(1-2*K)
     U[0]*=1-2*D
     U[3]*=-1
     from check_planes448 import wh
     delta=64*U.astype(bool).sum()-4*np.maximum(abs(wh(U.ravel()))-16,0).sum()
     I=((Q==0)&D).sum()
     j=K[D&(Q==0)].sum()
     p=224*(40-j)+192*32+32*(I-j)+192*37+delta-24256
     mins=min(mins,p)
  assert mins>0
  print("Cubic type",z,"minimum excess",mins)
