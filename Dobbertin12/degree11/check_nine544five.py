from itertools import combinations,product
from check_r10pairs import rank,sq,mul
from check_planes448 import bits,possible,Avals
def form(g,v):
 q=set()
 for i in range(8):
  for j in range(i):
   if g&1:q.add((1<<i)|(1<<j))
   g>>=1
 for i,y in enumerate(v):
  for bit in bits(y):q.add((1<<(8+i))|bit)
 return q

def pols(q,n):
 m=n&-n
 h=set()
 for e in q:
  if e&8:continue
  if e&m:
   for b in bits(m^n):h^={b|(e^m)}
  else:h^={e}
 return m,[h^{7^m},h,h^{7^m,48,192},h^{48,192}]

def span(q,d):
 s={0}
 for y in bits(d):
  v=sum(p^y for p in q if p&y)
  s.update([i^v for i in s])
 return s

def hr(P):
 return rank([sum(a^j for a in P if j&a) for j in bits(2047)])//2
phases=[(244977920,(1,2,8)),(110759936,(1,2,8)),(12783616,(1,8,16)),(176689152,(1,8,18)),(42467328,(1,8,18))]
def limits(P,X,Y):
 Z=[X,set(),X^Y,Y]
 out=[]
 for i in (0,2,3):
  R=P[i] if i>1 else set()
  out.append((i,(i,1),min(hr(R),hr(R^Z[i]))))
  out.append((i,tuple(set(range(4))-{1,i}),min(hr(R^X),hr(R^Z[i]^X))))
 return out
def floor(p,t):
 d=[0,0,0,0]
 r=tuple(sum(i<=h for i in (64,96,112,120)) for h in t)
 if sum(r)<1:return 999
 for i,z,x in p:d[i]=max(d[i],x-sum(r[j] for j in z))
 return [0,32,64,80][d[0]]+max(8,[0,8,40,56][d[2]]+[0,16,48,64][d[3]])
def opt(l,M):
 vals=[d for d in Avals() if possible(l,M,d)]
 return sorted(set(next(d for d in vals if d>=j) for j in [0,64,96,112,120]))
def first():
 for g,v in phases:
  for n in range(1,8):
   m,p=pols(form(g,v),n)
   P=limits(p,{7^m},{48,192})
   t=tuple(hr(h)for h in p)
   if g==244977920 or n==1:assert t==(3,3,3,3)
   for M in [32,48,56,60]:
    for d in product(*(opt(l,M)for l in t)):
     if M+sum(d)+floor(P,d)<=321:assert M==32 and min(d)>=64
 print("All small inactive sections with invariant fourth part excluded except the four-64 case")
def search(n,skip):
 g,v=phases[0]
 m,p=pols(form(g,v),n);d=2047^8^m
 Z=[span(h,d)for i,h in enumerate(p)if i!=skip]
 C=set.intersection(*Z)-{0}
 G=[sq(h) for i,h in enumerate(p) if i!=skip]
 ct=0
 for a,b in combinations(sorted(C),2):
  if a^b<b:continue
  U=mul(set(bits(a)),set(bits(b)))
  for l in C-{a,b,a^b}:
   u=next(i for i in range(1,2048)if not (i&~d) and all((i&r).bit_count()%2==z for r,z in [(a,0),(b,0),(l,1)]))
   v=set()
   for r in G[0]:
    for bit in bits(r&u):v^={r^bit}
   zero=G[0]^mul(v,set(bits(l)))
   if mul(set(bits(a)),zero)or mul(set(bits(b)),zero):continue
   if all(any(not mul(zero^h,set(bits(y))) for y in (l,l^a,l^b,l^a^b))for h in G):ct+=1
 return ct
if __name__=='__main__':
 first()
 for n in [4,5,6,7]:
  for i in range(4):assert search(n,i)==0
  print("Mask",n,"no factor configuration")
