from check_mv8 import *
from itertools import permutations
for r in (1,2):
 t=ts(3,r,1)
 A=list(set(permutations(t)))
 KK=[tuple(((a&c).bit_count()+b)&1 for a in range(8)) for b in range(2) for c in range(8)]
 out={}
 for R in poss(3,r):
  h=3-(R.count((0,r)).bit_length()-1)
  j0=zeroJ(3,r,tuple(sorted(R)))
  J=1568+j0+sum(7*wi(3,i)+(14*wC(3,r) if h<2 and i==0 else 0) for i,k in R[1:])
  if J+616>3264:continue
  for n in set(t):
   f0=zeroF(3,r,n,tuple(sorted(R)))
   ep=J+f0+7*(88+n)
   if ep>3264:continue
   key=h,j0,f0,n,tuple(sorted(R))
   mn=99999
   for V in A:
    if V[0]!=n:continue
    F=[[cost(3,r,b,i,k,l) for l in range(3)] for b,(i,k) in zip(V,R)]
    F[0]=[6*n,0,6*min(q for p,q in pset(3,r,n,0,r) if p+q==16)]
    low=sum(min(u) for u in F)
    if ep+low>min(mn,3264):continue
    L=min(sum(u[2] for u in F),min(sum(u[a] for u,a in zip(F,K)) for K in KK))
    mn=min(mn,ep+L)
   if mn<=3264:out[key]=min(mn,out.get(key,99999))
 print(r,len(out))
 for (h,j,f,n,R),e in sorted(out.items(),key=lambda t:t[1]):
  print(e,h,j,f,n,''.join(str(i)+str(k) for i,k in R))
