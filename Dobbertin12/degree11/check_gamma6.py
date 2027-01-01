"""Tests on five index coordinates."""
from fractions import Fraction as Q
def span(b):
 h=[0]
 for x in b:h+=[a^x for a in h]
 return h
V=[sum((x>>i&1)<<x for x in range(32)) for i in range(5)]
mask=(1<<32)-1
A=span(V+[mask])
q=(V[0]&V[1])^(V[2]&V[3])
B={(x&y)^z for x in A for y in A for z in A} - set(A)
assert len(B)==64*155
parts={}
for n,T in [(12,mask^q),(16,q^V[4])]:
 for i,row in [(0,A),(1,B)]:
    parts[n,i]={((y&~T).bit_count(),(y&T).bit_count()) for y in row}
    for h,w in parts[n,i]:
        assert w<=3*h+(8 if i and n==12 else 0)
        if i==0 and n==16: assert 3*w<=5*h
 parts[n,2]={(h,w) for h in range(0,n+1,2) for w in range(0,33-n,2) if h+w in (12,16,20)}
for n in (12,16):
 costs=[]
 for i in range(3):
  for i0,q0 in parts[n,i]:
   for i1,q1 in parts[28-n,i]:
    n1=28-n
    costs.append(Q(n,8)+Q(n1,4)+Q(3*i0,8)+Q(n1-i1,8)+Q(3*(36-q0-q1),28))
 print('Rank-one variation, inactive zeros',n,'minimum',min(costs))
 assert min(costs)>=Q(44,7)
