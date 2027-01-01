"""Eliminate the seven scalar M profiles in cubic1024.md. No LP solver."""
from itertools import product
import check_cubic1024 as old
from check_cubic1024 import active,inactive,sign
def cells():
 out={}
 for q,m,d in product(range(2),repeat=3):
  L=[]
  for p,z in product(range(2),repeat=2):
   if not q and p:continue
   if q and z!=(p^1^d):continue
   W={};U={}
   for v,r,c in active(m+4*q):
    if p!=r:continue
    s=sign(p^1 if q else z^m^d)
    val=c*16+s*sign(d)*8*(v[0]+sign(q^m)*v[1])
    x=s*v[0]
    W[x]=min(W.get(x,10**8),val)
   for y,C in inactive(m+4*(1-q),z if q else z^m):
    Y=y[0];U[Y]=min(U.get(Y,10**8),C*16+8*sign(d)*Y)
   L.append(min(C+W[x]+(x-y)**2 for y,C in U.items()for x in W if (x+y)%4==3))
  out[q,m,d]=min(L)
 return out
def labels(t):
 for i in range(1,5):
  for k in range(4-i,5):
   for a,b in product(range(-1,2),repeat=2):
    if (i==4 and not a) or (k==4 and not b):continue
    if i+k==4 and a*b*(128-t)<0:continue
    w=128-a*(128>>i)
    n=(w+t-128+b*(128>>k))//2
    if 0<=n<=t and 0<=w-n<=256-t:yield i,k,w-n,n
def ceiling(t,n,u,pd,z,j):
 # Upper bound on p1+n0, or -1 if impossible.
 best=-1
 for p in range(10,t+1,2):
  d=max(10,pd-p)
  y=t-n
  for A,B,C,D,P,Y,E,_,_ in V:
   r=44800*(320-j)-A*(256-t-u)-B*u-C*(t-n)-D*n-P*p-E*d
   if r<0:
    y=-1
    break
   if Y:y=min(y,r//Y)
  if y>=z:best=max(best,p+y)
 return best

def bound(i,k,h,l,g,r):
 a,b,c=sorted((i,h,g))
 if min(k,l,r)==0:return 186
 if c==4:return 182 if a>=2 else 178
 if c==3:return 174 if (a,b)==(1,2) else 178
 return 170 if (a,b,c)==(1,1,2) else 174
data=old.cells()
V=[old.low(data,list(map(int,row.split())))for row in old.rows]
assert all(min(v[4:7])>=0 for v in V)
L=cells()
print("Local bounds",list(L.values()))
for t,n,u,i,k in [(120,36,108,3,1),(120,28,100,3,1),(136,36,60,2,2),(136,36,92,3,1),(136,28,84,3,1),(136,0,120,4,0),(136,32,88,4,1)]:
 pd={(3,1):32,(2,2):30,(4,0):46,(4,1):46}[i,k]
 z=max(3*(i==3),10-n,0)
 c=[256-t-u,u,t-n,n]
 cap={j:ceiling(t,n,u,pd,z,j) for j in range(170,195,4)}
 assert cap[190]<0 and (i!=2 or cap[178]<0)
 profiles=0;least=None
 for (h,l,a,b),(g,r,e,f) in product(labels(t),repeat=2):
  if (h,l,a,b)>(g,r,e,f):continue
  if not abs(h-g)<=i<=h+g:continue
  if not (abs(l-r)<=i<=l+r and abs(k-l)<=g<=k+l and abs(k-r)<=h<=k+r):continue
  def trace(x,y):return x%2 if x+y==4 else 0 if min(x,y)==1 else -1
  Tr=[trace(i,k),trace(h,l),trace(g,r)]
  if min(Tr)>=0 and sum(Tr)%2:continue
  j=bound(i,k,h,l,g,r)
  y=(a+e-u)//2
  x=(b+f-n)//2
  if t-n-x>cap[j]:continue
  d=[y,a-y,x,b-x]
  if any(not 0<=v<=w for v,w in zip(d,c)):continue
  profiles+=1
  def charge(h,g,r,d):
   raw=sum((w-v)*L[q,m,0]+v*L[q,m,1] for (q,m),w,v in zip(product(range(2),repeat=2),c,d))
   return raw-8*(256*(1<<h)+128*((1<<g)+(1<<r)))
  gap=max(charge(h,g,r,d),charge(g,h,l,[y,e-y,x,f-x]))-448*(320-j)
  if least is None or gap<least:least=gap
  assert gap>0,(t,n,u,j,h,l,g,r,d,gap)
 print(t,n,u,cap,profiles,least)
