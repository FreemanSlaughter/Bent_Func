from check_twisted8 import gen,rx
from itertools import combinations,product
from functools import lru_cache
mb=[1<<i for i in range(8)]
L=[sum(s) for s in combinations(mb,2)]
def wedge(x,y):
 z=0
 for a in x:
  for b in y:
   if not a&b:z^=1<<(a|b)
 return z
def solve(V,b):
 D={};K=[]
 for i,x in enumerate(V):
  e=1<<i
  while (k:=x.bit_length()) in D:
   m,n=D[k];x^=m;e^=n
  if k:D[k]=x,e
  else:K.append(e)
 s=0
 while (k:=b.bit_length()) in D:
  m,n=D[k];b^=m;s^=n
 if k:return -1,[]
 return s,K
q=[17,34,68,136]
C=sum(1<<(a+b) for a,b in combinations(q,2))
def sys(a):
 A=[1<<i|16<<j for i in range(4) for j in range(4) if a[i]>>j&1]
 W=[wedge(X,[l])for X in (A,q)for l in L]
 return A,solve(W,C)
def mask(A):return sum(1<<L.index(x) for x in A)
@lru_cache(None)
def pr(r):return rx(r,8)*10+rx(r^mask(q),8)
def solutions():
 D={}
 for a in gen():
  t,(s,K)=sys(a)
  if s<0:continue
  A=mask(t)
  S=[s]
  for k in K:S+=[x^k for x in S]
  for y in S:
   B=y%(1<<28);Q=y>>28
   key=tuple(sorted(pr(r) for r in [A,B,A^B])),tuple(sorted(pr(r^Q) for r in [0,A,B,A^B]))
   D[key]=(A,B,Q)
 return D
def l3():
 L3=[t for t in L if t&136==0]
 q3=mask(q[:3])
 ans=set()
 for a in gen(3):
  P=[1<<i|16<<j for i in range(3) for j in range(3) if a[i]>>j&1]
  s,K=solve([wedge(P,[l]) for l in L3],sum(1<<(a+b) for a,b in combinations(q[:3],2)))
  if s<0:continue
  X=[s]
  for k in K:X+=[v^k for v in X]
  for x in X:
   p=mask(P)
   r=mask([m for j,m in enumerate(L3) if x>>j&1])
   ans.add(tuple(sorted((rx(t,8),rx(t^q3,8)) for t in (p,r,p^r))))
 return ans
def ext(i,k,d):
 return {(i+1,kk)for kk in [k,k+1]if kk==k or k<3} if d else {(ii,k+1)for ii in [i,i+1] if ii==i or i<3}
def choices():
 out=set()
 for R in l3():
  for a,b in product(range(2),repeat=2):
   for I in product(*(ext(i,k,c) for (i,k),c in zip(R,(a,b,a^b)))):
    out.add(tuple(sorted(10*i+k for i,k in I)))
 return out
if __name__=='__main__':
 z=sorted(solutions())
 t=sorted(choices())
 assert len(z)==13 and len(t)==22
 print("Top zero, sorted rank pairs of triple and coset")
 for u,v in z:print(u,v)
 print("Possible linear factor in C+PR", t)
