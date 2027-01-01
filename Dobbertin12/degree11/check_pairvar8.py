from itertools import product,combinations
from fractions import Fraction as Q
for d,r in [(1,3),(2,2),(2,3)]:
 n=256>>d
 m=lambda i:n//2-(n>>(1+i))
 out=set()
 for I in product(range(4),repeat=7):
  I=(0,)+I
  if any(I[a^b]>I[a]+I[b] for a,b in combinations(range(1,8),2)):continue
  h=3-(I.count(0).bit_length()-1)
  w=n//(8 if r==3 else 16)
  j0=max(w,Q(sum(map(m,I)),8))
  if h==1 and max(I)==1:j0=max(j0,Q(n,8)+(n//32 if r==3 else 0))
  j=j0+sum(Q(n,4)+max(Q(m(i),4),Q(w,2) if h<2 else 0) for i in I[1:1<<d])
  beta=sum(2**i for i in I[4:4+(1<<d)])
  f=32+max(8,Q(3*8,14)+Q(1792-128*beta,72))
  if j+f<=Q(3128,28):
   out.add((h,tuple(sorted(I[1:1<<d])),tuple(sorted(I[4:4+(1<<d)])),float(j), float(f)))
 print(d,r,len(out));print(*sorted(out),sep='\n')
