"""Signed Walsh bounds for the three parallel sections in profile 14,40,41."""
from itertools import product
from collections import Counter
def mono(u):return sum(1<<i for i in range(32) if i&u==u)
T=mono(3)^mono(12)
C=mono(15)
M=[mono(i) for i in range(32) if i.bit_count()==2]
def fw(s):
 if len(s)==1:return s
 x,y=fw(s[::2]),fw(s[1::2]);return [a+b for a,b in zip(x,y)]+[a-b for a,b in zip(x,y)]
def spectrum(v):return tuple(sorted(Counter(abs(x) for y in [v,v^T] for x in fw([1-2*(y>>x&1)for x in range(32)])).items()))
L=[0]
for a in M:L+=[x^a for x in L]
def G(v):return sum((((mono(i)&v).bit_count()%2)*i)for i in range(32) if i.bit_count()==1)
D=[set(),set()]
for u in L:
 v=G(C^(T&u))
 D[int(v!=0)].add(spectrum(u^(1+(1<<v) if v else 0)))
# Entries are absolute coefficients divided by four. Costs scaled by 5.
def price(i):return max(0,20*i-24)
def rule(k,i):
 if k==2:return 4*i*i
 return price(i)+(6 if i==1 and k==0 else 2 if cs==(1,1,1) and i==1 else 0)
def pmax(k):
 return 512 if k==2 else max(sum(v*rule(k,a//4) for a,v in row) for row in D[k])
for cs,lim in [((0,1,1),9),((1,1,1),9.4375),((0,1,2),9.4375)]:
 for t in product(range(9),repeat=3):
    assert 5*max(4*max(t),2*sum(t))<=24+sum(rule(k,i)for k,i in zip(cs,t))
 val=(24*64+sum(map(pmax,cs)))/320
 print(cs,val)
 assert val<lim
