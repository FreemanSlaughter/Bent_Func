"""Exact scalar and vector counts for a single triple with zero quadratic classes."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement as cwr

limit=Q(361,14)
E=set()
for i in range(4):
 for k in range(3-i,4):
  for s in [-1,0,1]:
   for v in [-1,0,1]:
    if s*v>0 and i+k==3:continue
    h=32-32*s//(1<<i)
    d=4+32*v//(1<<k)
    n=(h-d)//2;q=(h+d)//2
    if min(n,q,28-n,36-q)<0:continue
    if n or q:E.add((i,n,q))

def cost(n,q,maxcount):
 return Q(7,2)+3*n/8+(Q(5,2)*(36-q)+3*(36-maxcount))/28

rows=set()
for i,n,q in E:
 j=(14,16,17,Q(37,2))[i]
 f=cost(Q(n),q,max(36-q,q))
 if f+j<=limit:
    rows.add((i,n,q))
    print(i,n,q,'slack',limit-j-f)
assert rows=={(0,12,20),(1,4,12),(1,6,10),(2,6,26),(2,10,30),(3,0,36)}
count=0
for R in cwr(E,3):
 if any(max(P)*2>sum(P) for P in list(zip(*R))[1:]):continue
 n=sum(t[1] for t in R)/Q(2)
 q=sum(t[2] for t in R)/Q(2)
 if n>28 or q>36:continue
 m=max([36-q]+[q-t[2] for t in R])
 j=8+max(6 if sum(t[0] for t in R)==0 else 8,3*sum(32-32//(1<<i) for i,_,_ in R)/Q(16))
 f=cost(n,q,m)
 assert f+j>limit,(R,n,q,j,f)
 count+=1
print('Excluded triples of component profiles',count)
