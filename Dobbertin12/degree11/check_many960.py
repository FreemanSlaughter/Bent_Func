"""Zero internal matrices and at least two independent polar components."""
from itertools import product
from math import isqrt
def charge(n):return max(0,18*n*1000-128*(1+isqrt(n*1000000)))
def budget(n):return (68*n+15*256-32)*250
def data(n):
 e=128-n
 s=set()
 for i,j in product(range(5),repeat=2):
  if i+j<4:continue
  for c,d in product((-1,0,1),repeat=2):
   if i+j==4 and c*d and c*d*e<=0:continue
   w=128+c*(128>>i)
   u=(w+e+d*(128>>j))//2;v=w-u
   if not (0<=u<=256-n and 0<=v<=n and w):continue
   s.add((i,j,u,v))
 return sorted(s)

from collections import Counter
from itertools import combinations_with_replacement as cwr
def score(n,L):
 f=max(10,sum(t[2] for t in L)/4)
 m=n-sum(t[3] for t in L)//2
 vs=[n-m-t[3] for t in L]
 f=(f+m/2)*28000+sum(map(charge,vs))
 return f
def oktrio(R):
 if any(2*max(v)>sum(v) for idx,v in enumerate(zip(*R)) if idx!=1):return False
 if any(2*max((X[0],Y[1],Z[1]))>X[0]+Y[1]+Z[1] for i,X in enumerate(R) for Y in [R[i-1]] for Z in [R[i-2]]):return False
 return True
def jtrio(I):
 J=max(46,sum(128-(128>>i) for i in I)/4)
 if I==(1,1,1):J=64
 if I==(1,1,2):J=60
 return J
def iterate(n):
 S=data(n)
 count=Counter();F={}
 for R in cwr(S,3):
  if R[0][0]==0 or not oktrio(R):continue
  if any(sum(v)>2*m for v,m in zip(list(zip(*R))[2:],(256-n,n))):continue
  f=score(n,R)
  J=jtrio(tuple(v[0] for v in R))
  if 28000*J+f>budget(n):continue
  key=tuple((t[0],t[1]) for t in R)
  print("No affine label",R,"lower bound in units of 1/28000",int(28000*J+f))
  count[key]+=1; F[key]=min(F.get(key,(99999999,)),(f+28000*J,R,J))
 print("Two projections, surviving rank pairs",count)
 assert set(count)=={((1,3),(2,2),(3,1)),((2,2),(2,2),(4,0)),
                     ((1,3),(3,1),(4,0)), ((1,3),(3,1),(4,1)),
                     ((1,4),(4,0),(4,1)), ((1,4),(3,1),(3,1))}
 assert F[((2,2),(2,2),(4,0))][1]==((2,2,36,60),(2,2,36,60),(4,0,0,120))


def pairs(x,y,z,m):return abs(x-y)<=z<=min(x+y,2*m-x-y)
def affine(n):
 for a in [56,64,72]:
  if a not in [n//2-4,n//2+4]:continue
  A=defaultdict(set)
  for i,k,x,y in data(n):
   if i==0:continue
   for j,p,z,w in data(n):
    if (i,k)!=(j,p) or not pairs(x,z,128-a,256-n) or not pairs(y,w,a,n): continue
    A[(i,k)].add(((x+z-128+a)//2,(y+w-a)//2))
  out=[]
  for R in cwr(sorted(A),3):
   if not oktrio(R): continue
   if all(i+k==4 for i,k in R) and sum(i for i,k in R)%2:continue
   j=jtrio(tuple(i for i,k in R))
   f0=(128-a+n-a)/2
   lb=f0+sum(min(u-v for u,v in A[t]) for t in R)/4
   if lb+j>budget(n)/28000:continue
   vals=[]
   for L in product(*(A[t] for t in R)):
    if not all(pairs(*t,c) for t,c in zip(zip(*L),[128+a-n,n-a])):continue
    f=f0+sum(u-v for u,v in L)/4
    if f+j<=budget(n)/28000: vals.append((f,L))
   if vals:out.append((R,j,min(vals),len(vals)))
  print("Extra affine label, active",a,out)
  assert len(out)==5*(a==64)
  if out:
   assert out[0][:2]==(((1,3),(2,2),(3,1)),68) and out[0][2][0]==38
   for R,j,(f,L),cnt in out[1:]:
    assert f==32 and cnt==1 and all(u==0 for u,v in L)
    assert j==74 or (j==72 and R==((1,4),(3,1),(3,1)))
from collections import defaultdict
iterate(120)
affine(120)
