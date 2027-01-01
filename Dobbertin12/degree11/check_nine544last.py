"""Factor planes and projections at inactive weight 56."""
from check_nine544five import phases, form, pols, span, bits, sq, mul, rank
from itertools import combinations

def rk2(q,d):
 return rank([sum(1<<(x|y) for x in q if not x&y)
              for y in (a|b for a,b in combinations(bits(d),2))])

def test(n,u):
 g,v=phases[0]
 m,p=pols(form(g,v),n)
 d=2047^8^m
 Z=[span(h,d)for h in p]
 assert Z[0]==Z[1] and Z[2]==Z[3]
 C=set.intersection(*Z)-{0}
 G=[sq(h) for h in p]
 for e in G[:2]:
  for f in G[2:]:
   assert rank([sum(1<<(x|y) for x in e^f if not x&y) for y in bits(d)])==9
 i=2*u
 ct=[0]*4
 for a,b in combinations(sorted(Z[i]-{0}),2):
  if a^b<b:continue
  U=mul(set(bits(a)),set(bits(b)))
  # The annihilator has a basis of vectors of weight at most three.
  vectors=[v for v in range(1,2048) if not v&~d and v.bit_count()<=3
           and not ((v&a).bit_count()| (v&b).bit_count())&1]
  for l in C-{a,b,a^b}:
   v=next(j for j in vectors if (j&l).bit_count()%2)
   T=set()
   for r in G[i]:
    for bit in bits(r&v):T^={r^bit}
   K=mul(T,set(bits(l)))
   zero=K^G[i]
   if mul(set(bits(a)),zero) or mul(set(bits(b)),zero):continue
   ct[0]+=1
   R={a,b,a^b,l^a,l^b,l^a^b}
   if sum(not mul(K^G[i^1],set(bits(y))) for y in R)<3:continue
   ct[1]+=1
   targets=[j for j in (i^2,i^3) if any(not mul(K^G[j],set(bits(y))) for y in R)]
   if not targets:continue
   ct[2]+=1
   H=mul(U,set(bits(l)))
   for w in range(1024,2048):
    if w&~d or any(w>r^w for r in R|{l}):continue
    M=K^mul(H,set(bits(w)))
    for j in targets:
     ct[3]+=1
     assert rk2(M^G[j],d)==23
 print(n,u,*ct,flush=True)

for n in range(1,8):
 for u in [0,1]:test(n,u)
