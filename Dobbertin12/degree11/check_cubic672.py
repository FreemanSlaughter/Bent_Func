"""Compatibility of the third parts in P10. See cubic672.md."""
from check_medium672 import (combinations, spaces, E, basis, kernels, ops, lower,
                             inactive, rank)
from check_high640 import wh
import numpy as np

def mul(f,g):
 t=set()
 for a in f:
  for b in g:t^={a|b}
 return t
def top(t,d):return {a for a in t if a.bit_count()==d}
def enc(g):return sum(1<<v for v in g)
axes=[1<<j for j in range(9)]
def lin(i):return {a for a in axes if a&i}
def coeffs(g):
 # Two factors, six essential variables. Cubic corrections are contractions.
 assert E.rk(g,1)==7
 assert rank([enc({t^i for t in g if t&i}) for i in axes])==6
 a,b=basis(kernels([ops(g,i) for i in axes]))
 ab=mul(lin(a),lin(b))
 N={}
 for i,j in combinations(axes,2):
    h=mul(ab,{i+j})
    y=enc(top(h,4))
    while y:
        r=y.bit_length()
        if r in N:
            u,v=N[r];y^=u;h^=v
        else:N[r]=y,h;break
 v=enc(g);h=set()
 while v:
    r=v.bit_length();u,w=N[r];v^=u;h^=w
 assert top(h,4)==g
 return enc(top(h,3)),[enc({t^i for t in g if t&i}) for i in axes]+[enc(top(mul(ab,{i}),3)) for i in axes]
def solve(K,P,Q):
 G=[E.sq(p) for p in P]
 S=set()
 for i in range(4):
    a=set(P[i])
    for j in axes:
        if Q[i]^Q[i+4*j]:a.add(j)
    for x,y in combinations(a,2):
        if (x|y).bit_count()==3:S^={x|y}
 C=enc(S);R=[]
 for g in G:
    c,r=coeffs(K^g)
    C^=c;R+=r
 return rank(R)==rank(R+[C])
def go(u,v):
 Q=E.phase(10,0,u,[v])
 assert sorted(np.unique(abs(wh(1-2*Q)),return_counts=True)[0])==[0,64]
 P=E.pol9(E.phase(10,0,u,[v]))
 d,M,g,T=E.Tv(10)
 Z=E.pol9(T[np.arange(2048)%len(T)])
 G=[E.sq(p) for p in P]
 W=[E.image(p) for p in P]
 assert all(len(j)==64 for j in W)
 assert min(E.rk(G[i]^G[j],1) for i,j in E.PAIRS)>=8
 tested=0
 seen=set()
 for tr in combinations(range(4),3):
  I=set.intersection(*[W[j] for j in tr])
  L=[0]
  for b in basis(I):L+=[x^b for x in L]
  assert set(L)==I
  for coords in spaces(len(I).bit_length()-1,4):
   K=E.wedge([L[b] for b in coords])
   if frozenset(K) in seen:continue
   seen.add(frozenset(K))
   vals=[lower(frozenset(K^a))for a in G]
   if 32+sum(max(48,t) for t in vals)+inactive(K,Z)<=246:
    assert inactive(K,Z)>=8 and not solve(K,P,Q)
    tested+=1
 print('mask',u,'slope',v,'distinct volumes',len(seen),'compatible with cost',tested)
 assert len(seen)==31 and tested==16
 print('No compatible cubic sum for A=32.')
if __name__=='__main__':
 go(830736384,16);go(4320397312,17)
