import itertools
from collections import Counter
def w(x,r):return (x>>r)&1
def dot(x,y):return (x&y).bit_count()&1
def p(x):return (x&3)==3
Q=sum((p(x)^p(x>>2))<<x for x in range(64))
A=[sum((dot(x,i)^w(i,6))<<x for x in range(64)) for i in range(128)]
T=[~Q^A[c*16] for c in range(4)];T=[t&A[64]for t in T]
wt=int.bit_count
from functools import lru_cache
def rs(i):return i//16%4
@lru_cache(None)
def f(c,z,k,a):
 t=T[c]
 return min(7*wt(b&~t)+5*wt(t&~b)+6*wt(t&(b^A[64*k])) for r in range(128) if rs(r)==z for b in [(Q if a else 0)^A[r]])

p0=sum(p(x)<<x for x in range(64));p1=A[1]&A[16]
from itertools import combinations,product
P=[A[1<<i]&65535 for i in range(4)]
W=[0]
for i,j in combinations(range(4),2):W += [t^(P[i]&P[j]) for t in W]
li=[A[i]&65535 for i in range(16)];li+= [x^65535 for x in li]
def tr(u):return wt(u&Q)%2
@lru_cache(None)
def wt0(u):return min(wt(u^x) for x in li)
@lru_cache(None)
def wt1(u):return min(wt((u^x)&~Q) for x in li)
def cost(r,a,b,k):
 if r<0:return 16 if k else max(4,2*wt0(a),2*wt0(b))
 if not r:return 10 if k else 2*max(wt1(a),wt1(b))
 R=(b,a,a^b)[r-1];P=(a,b,a)[r-1]
 return max(wt0(R^(k*(Q&65535))),2*(not tr(P)))
@lru_cache(None)
def extra(l,j,h,Y):
 v=9999;arg=None
 def check(t):
    nonlocal v,arg
    a,b,c,d=t
    # add wt discounts
    g=14*(2*a+b+c+d-4)
    if Y:
        al=4 if l==0 else 0
        g+=min(12*max(0,al-a)+6*max(0,16-b),6*max(0,24-b),12*max(0,8-a))
    if g<v:v=g;arg=t
 check((2 if l else 4,8,2 if j else 4,2 if h else 4))
 for a,b in product(W,repeat=2):
  for k in [1,2,4,8,7,11,13,14]:
   check(tuple(cost(r,a^((i&1)*(Q&65535)),b^((i>>1)*(Q&65535)),w(k,i)) for i,r in enumerate([l,-1,j,h])))
 return v,arg
import sys
count=cases=0
for ln in sys.stdin:
 if len(ln.split())<4:continue
 p,c,k,x,m,l,u,v,j,h,g,kp=map(int,ln.split())
 count+=1
 if p:
    assert p in (1,8) and l==0 and (j,h)==(2,3)
    if k!=4:
        assert p==1 and kp==0
        continue
    P = p0 if p==1 else p1
    minimum = 28 if p==1 else 32
    assert kp <= (72 if p==1 else 16)
    assert min(wt(x&~(Q|b))for y in A for b in[P^y]if wt(Q|b)<=minimum+kp//14 for x in A[1:])*12>kp
    assert 224-max(112,f(c^2,u,1,1)+f(c^3,v,1,1))>kp
    continue
 cases+=1
 assert kp<=184
 K=[w(k,2)^dot(i,k)for i in range(4)]
 prices=[f(c^i,r,K[i],1)for i,r in [(2,u),(3,v)]]
 old=max(112,sum(prices))
 new=max(224,sum(max(56,t) for t in prices))
 vals=[extra(l,j,h,w)for w in [0,1]]
 assert min(vals[0][0]+new-old,vals[1][0])>kp
assert count==91 and cases==82
print("J reaching zero excluded on all 91 residual slope tests.")
