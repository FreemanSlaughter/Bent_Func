"""Check residual class profiles on constant quotient maps."""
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
    if i<=1:assert 14+Q(21,2)+Q(n,8)+Q(5*(36-q),56)>limit

def test(n,q,m,s=0):
    return 7+Q(28-n,8)+Q(s,4)+(Q(5,2)*(36-q)+3*(36-m))/28
def test0(n,q,m):
    return Q(7,2)+3*n/8+(Q(5,2)*(36-q)+3*(36-m))/28

A=set()
B=set()
for i,n,q in E|{(0,0,0)}:
 j=(14,16,17,Q(37,2))[i]
 for s in (n,0):
    f=test(n,q,max(q,36-q),s)
    if j+f<=limit:A.add((i,n,q,s))
 if 19+test0(Q(n),q,max(q,36-q))<=limit:B.add((i,n,q))
for R in cwr(sorted(E),3):
 if any(max(P)*2>sum(P) for P in list(zip(*R))[1:]): continue
 n=sum(t[1] for t in R)/Q(2)
 q=sum(t[2] for t in R)/Q(2)
 if n>28 or q>36:continue
 m=max([36-q]+[q-t[2] for t in R])
 j=8+max(6 if sum(t[0] for t in R)==0 else 8,3*sum(32-32//(1<<i) for i,_,_ in R)/Q(16))
 for i0,n0,q0 in R:
    f=test(n,q,m,n0)
    if f+j<=limit:A.add((R,n0,q0))
 if 19+test0(n,q,m)<=limit:B.add(R)
print("F rank-one constant, J zero", *sorted(A,key=str),sep="\n")
print("F zero, J nonzero", *sorted(B,key=str),sep="\n")
