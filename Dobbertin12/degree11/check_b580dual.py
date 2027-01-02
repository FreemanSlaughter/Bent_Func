"""Integer duals at weight 580. Run via verify_b580.sh."""
from check_b580flat import two,wt,p,y
from check_planes448 import wh
import sys,json
from functools import cache
from itertools import product
from pathlib import Path
import numpy as np

path=Path(sys.argv[1])
masks=json.loads(Path(__file__).with_name('b580masks.json').read_text())

def lab(cls):
 global X,B,q0,Q,A,P,L,E,cell,R0
 X,B,q0,Q,A,P,L,E=two(cls)
 B=B.flatten();L=L.flatten().astype(int); R0=1-2*q0.flatten()
 e=np.arange(1024)>>8
 if cls=='A':
  cell=9*e+np.tile(3*p(y&15)+p(y>>4),4)
 else:
  cell=24*e+np.tile(((y&1)*3+p(y&15))*4+p(y>>4&3)*2+p(y>>6),4)
 _,cell=np.unique(cell,return_inverse=True)

def values(F,T,M,C):
 g=4*T*(1-M)*(1-2*F)*R0*(1-2*T)
 cost=224*C+112*(M*(1-T)).sum()+144*(T*(1-M)).sum()-136*T.sum()+2048+256
 return cost,abs(wh(g))
def quad(g):
 z=y*0
 for i in range(8):
  for j in range(i):
   if g&1:z^=(y>>i)&(y>>j)&1
   g>>=1
 return z
@cache
def odd(kind,t,k,v):
 # Index by the ordered list of occupied cells. All entries are integers at scale 128.
 c=cell
 if kind=="fix": c=2*cell+((x>>1)&1)
 if kind=="var": c=2*cell+(wt(x&v)%2)
 _,idx=np.unique(c,return_inverse=True)
 mask=np.array(masks[kind][k])
 if len(mask)<=idx.max():return -10**10,0
 f=mask[idx]
 row=np.full(1024,10**8)
 H=L*(t^(X.ravel()&1))
 # Each admissible residue pair has at most five lifts per coordinate.
 r=(R0+4*B+17)%8-17
 s=(R0+4*(B^L)+17)%8-17
 for i,j in product(range(5),repeat=2):
  a=r+8*i
  b=s+8*j
  ok=(a<=17)&(b<=17)
  if t>=0:ok&=(a-b-4*L-8*H)%16==0
  if ok.any():row[ok]=np.minimum(row[ok],(128*(510-a*a-b*b)-f*(a+b))[ok])
 assert row.max()<10**8
 return row.sum(),abs(wh(f))

def excess(data,kind,t=-1,v=0):
 cost,peak=data
 for k in range(len(masks[kind])):
  a,b=odd(kind,t,k,v)
  u=128*cost+a-np.maximum(128*peak,b).sum()
  if u>0:return u
 return -1
def rec(row):
 z,h,m,C,n,v,eps,room,*mm=row
 if cls=="B":assert (mm[0]^mm[1]^mm[2]^mm[3])&255==0
 R=np.tile(Q,4)^(m>>e&1)
 M=(eps>>e&1)^(wt(v&x)&1)
 T=R^M
 K=np.tile(A^quad(z),4)^((e&1)*P[x%256])^(wt(np.array(mm)[e]&x&255)%2)^(np.array(mm)[e]>>8)
 assert n==T.sum() and C==(K*(1-R)).sum()
 return K^L,T,M,C
x=np.arange(1024); e=x>>8
for jj,cls in enumerate("AB"):
 lab(cls)
 odd.cache_clear()
 tests=[]
 # m=768. The special section contributes to g only on Q=1.
 for row in (path/'rr.log').read_text().splitlines():
  data=row.split()
  if data[:2]!=[str(jj),'768']:continue
  _,_,z,n,label,k,h,beta,room=map(int,data)
  assert n==528 and label==3
  F=A^P^quad(z)^(wt(y&beta)%2)^(beta>>8)
  assert (F*(1-Q)).sum()==k
  tests.append((F,k+h))
 if cls=="A":tests.append((A^P,40))
 assert len(tests)==(3 if cls=="A" else 6)
 for F,C in tests:
  u=excess(values(np.tile(F,4),np.tile(Q,4)^(e!=3),1-L,C),cls)
  print(cls,768,C,"scaled excess",u)
  assert u>0
 # m=512
 rows=np.loadtxt(path/("rr"+str(jj)),int)
 assert len(rows)==(7280 if cls=="A" else 6120)
 low=10**10
 for row in rows:
  F,T,M,C=rec(row)
  v=int(row[5])
  if cls=="B":
   assert row[2]==0
   # Exchange the two final two-bit blocks. This preserves all Z data.
   if row[0] in (16447,134217728):
    sw=(x&~240)^((x&48)<<2)^((x&192)>>2)
    assert all(np.array_equal(t[sw],t) for t in [R0,B,L,X.ravel()&1])
    F,T,M=F[sw],T[sw],M[sw]
    v=int(sw[v])
  data=values(F,T,M,C)
  if cls=="A":
   u=excess(data,'A')
  else:
   u=10**10
   for t in (0,1):
    w=excess(data,'fix',t)
    if w<=0:w=excess(data,'var',t,v)
    u=min(u,w)
  assert u>0,row
  low=min(low,u)
 print(cls,512,"records",len(rows),"least scaled excess",low)
