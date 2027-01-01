from itertools import permutations
from collections import Counter
import sys
def table(W):
 masks=[(1<<i) for i in range(10)]
 blocks=[[1<<i for i in range(a,b)]+[(1<<b)-(1<<a)] for a,b in ([(0,6),(6,8),(8,10)] if W==520 else [(0,4),(4,8),(8,10)])]
 for S in blocks:
  for u,v in zip(S,S[1:]):
   yield [m if m not in [u,v] else (u^v^m) for m in masks]
def rref(ms):
 out=[]
 for i in range(9,-1,-1):
  P=[m for m in ms if m>>i&1]
  if not P:continue
  a=P[0]; ms=[v^a if v>>i&1 else v for v in ms if v!=a]
  out=[v^a if v>>i&1 else v for v in out]+[a]
 return tuple(out)
def tr(m,T):
 r=m&1024
 for i in range(10):
  if m>>i&1:r^=T[i]
 return r
c=Counter();seen=set()
for l in sys.stdin:
 W,n,*M,b=map(int,l.split())
 y=rref([x|((b>>j&1)<<10) for j,x in enumerate(M)])
 if (W,y) in seen: continue
 stack=[y];seen.add((W,y));ct=0
 while stack:
  Y=stack.pop();ct+=1
  for t in table(W):
   z=rref([tr(m,t) for m in Y])
   if (W,z) not in seen:stack.append(z);seen.add((W,z))
 print(W,n,*M,b,ct)
assert len(seen)==690
