"""Derivative bounds on eight bits for the top C + q times a two-form."""
from itertools import combinations,product
from functools import lru_cache
from math import isqrt
def rank(S):
 d={}
 for v in S:
  while v and (b:=v.bit_length()) in d:v^=d[b]
  if v:d[v.bit_length()]=v
 return len(d)
def idx(A,Y):
 return sum(((A[u]&v).bit_count()%2)<<i for i,(u,v) in enumerate(combinations(Y,2)))
def rx(i,n=5):
 V=[0]*n
 for a,(u,v) in enumerate(combinations(range(n),2)):
  if i>>a&1: V[u]^=1<<v;V[v]^=1<<u
 return rank(V)//2
r=[16-(16>>rx(i)) for i in range(1024)]
@lru_cache(None)
def small(p,q):
 return 2*min(r[i]+r[i^p]+r[i^q]+r[i^p^q] for i in range(1024))
def check(a):
 q=[(v>>4)^((v&15)<<4) for v in range(256)]
 b=[sum((1<<j) for j in range(4) if a[j]>>i&1) for i in range(4)]
 p=[0]*256
 for i in range(1,256):
  m=i.bit_length()-1;p[i]=p[i^(1<<m)]^((a[m]<<4) if m<4 else b[m-4])
 c=[u^v for u,v in zip(p,q)]
 I=rank(p)//2;K=rank(c)//2
 R=0
 for v in range(1,256):
  Y=[]
  for u in range(1,256):
   if (u&q[v]).bit_count()%2 or (u&p[v]).bit_count()%2:continue
   if rank([v,u]+Y)==len(Y)+2:Y.append(u)
   if len(Y)==(6 if not p[v] or p[v]==q[v] else 5):break
  if len(Y)==5:R+=small(idx(p,Y),idx(q,Y))
  else:R+=64-(64>>rx(idx(c if not p[v] else p,Y),6))
 w=128-isqrt(16384-R//2)
 return I,K,w
def gen(n=4,b=0):
 if n==0:
  yield ();return
 for k in range(1,n+1):
  for a in range(2**k):
   for add in gen(n-k,b+k):yield tuple(1<<(b+j+1) for j in range(k-1))+(a<<b,)+add
if __name__=='__main__':
 D={}
 for a in gen():
  i,k,w=check(a)
  D.setdefault((i,k),set()).add(w)
 print(D)
 for i,k in D:
  assert min(D[i,k]) >= {(2,2):30,(2,3):35,(2,4):37,(3,3):40,(3,4):42,(4,4):44}.get(tuple(sorted((i,k))),0)
