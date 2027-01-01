"""Small filters for nonconstant quadratic classes with pure u quadratic terms."""
from itertools import combinations,product,permutations
from collections import Counter
from check_triple import counts

mk=[16,32,48,56,40,48,56,52]
pk=[0,0,0,0,4,4,4,6]
def jcost(t):return 7*mk[t]
def scost(t):return max(14*pk[t],12*pk[t]+320-9*mk[t])
cap=[0,16,16,24,32,32,38,40,43,48,48]
def theta(n):return max(0,32*(9*n-cap[n]))
def extra(a,b,c,d):
 return min(96*(b+c+d)+min(theta(i)-96*i for i in range(b+1)),96*(a+b))
def lower(ct):
 return 176*ct[0]+32*ct[1]+56*ct[4]+56*ct[5]+56*ct[6]+84*ct[7]+extra(*ct[:4])
from itertools import combinations_with_replacement as cwr
from functools import lru_cache
@lru_cache(None)
def assign(d,F,half=False):
 r=16>>d
 ns=counts[d]
 def cost(n):
  a=[0]*8
  for i,x in enumerate(F):a[x]+=r-n[i]
  return sum(jcost(x)*n[i]for i,x in enumerate(F))+lower(a)
 if d<=2:possible=set(p for n in ns for p in permutations(n))
 else:
  def ways(F,n):
   if len(F)==0:yield ();return
   t=F[0];k=F.count(t)
   for s in cwr(set(n),k):
    m=Counter(n);m.subtract(s)
    if min(m.values())<0: continue
    for rest in ways(F[k:],tuple(m.elements())):yield s+rest
  possible=ways(F,ns[0])
 return min((cost(n),n)for n in possible if not half or sum(n[i]for i,x in enumerate(F)if x<4) in (2,4))
def profile(g,r):
 term=[9<<j for j in range(r)]+[96>>(2*j)for j in range(g)]
 return [sum(((x&7)==0)^((sum((x&t)==t for t in term)+(x&l).bit_count())%2)for x in range(128))for l in range(128)]
N={i:profile(*gr)for i,gr in enumerate([(0,0),(0,1),(0,2),(0,3),(1,0),(1,1),(1,2),(2,0)])}
def ec(t,n,b):
 m=mk[t];p=pk[t]
 return max(14*p*n,12*p*n+n*(544-9*b),12*p*n+n*9*(64-m)-16*cap[n])
def score(t,S):
 wt=[min(N[t][l],128-N[t][l])for l in S]
 return min(wt)
def af(t,n):
 from itertools import combinations_with_replacement as cwr
 def test(h):
  r=8>>h
  best=1e8
  for ns in cwr(range(min(3,r,n)+1 if r<=4 else n+1),1<<h):
   if sum(ns)!=n:continue
   gs=Counter(ns);e=list(gs)
   P={(0,)*len(e):0}
   for w in N[t]:
    b=min(w,128-w)
    Q=P.copy()
    for j,v in P.items():
     for i,a in enumerate(e):
      if j[i]>=gs[a]:continue
      k=j[:i]+(j[i]+1,)+j[i+1:]
      Q[k]=min(Q.get(k,1e8),v+7*b*a+ec(t,r-a,b))
    P=Q
   best=min(best,P[tuple(gs.values())])
  return best
 return [test(i)for i in range(4)]
def cells():
 for i,W in N.items():
  low=[min(b,128-b) for b in W]
  assert min(low)==mk[i]
  print(i,sorted(Counter(low).items()))
  if i in [2,4,5,7]:
   opt=[j for j,v in enumerate(low) if v==mk[i]]
   for b in opt:
    Y=[x^b for x in opt if x!=b]
    for u,v,w in combinations(Y,3):
     if u^v==w:continue
     S=[b^x for x in [0,u,v,w,u^v,v^w,w^u,u^v^w]]
     if all(x in opt for x in S):assert sum(W[x]>64 for x in S)%2==0
def coarse():
 ok=[]
 for d in range(1,5):
  r=16>>d
  for e,fj,ff in product(range(d+1),range(2),range(2)):
   if not e and fj and ff:continue
   S=16>>e
   j=7*((16-S*fj)*40+fj*(S*32-r*16))
   F=[(0,)*z+(1,)*b+(2,)*(S//r*ff-z-b)+(4,)*((16-S*ff)//r)for z in range(1+ff)for b in range(S//r*ff-z+1)]
   f=min(assign(d,Q,e==1 and ff)[0] for Q in F)
   if j+f<=5808:ok.append((d,e,fj,ff,5808-j-f))
 print('Coarse survivors',ok)
 for d in (2,3,4):
  r=16>>d;z=1<<(d-1)
  L=[assign(d,(0,)+(1,)*b+(2,)*(z-b-1)+(4,)*z,True)[0]for b in range(z)]
  Z=min(assign(d,(1,)*b+(2,)*(z-b)+(4,)*z,True)[0]for b in range(z+1))
  print('e=1',d,L,Z)
if __name__=='__main__':
 cells()
 coarse()
 print('Affine halves',[(min(af(t,2)),min(af(t,4)))for t in range(8)])

def one_dimension():
 for s in (1,4):
  print('Class of nonzero J half',s)
  for t,u in product(range(8),repeat=2):
   a,b=sorted([t,u])
   if s==1:
    if a<4 or (b==7 and a!=7)or abs(a-b)>1:continue
   else:
    if b<4 or (b==7 and a<4):continue
    if a<4 and not b-4<=a<=b-2:continue
   c=[0]*8;c[t]+=4;c[u]+=6
   x=7*(4*mk[t]+2*mk[u])+lower(c)
   j=7*(8*(16+mk[s])+(64 if s==1 else 48))
   h=min(af(t,4))+min(af(u,2))
   if j+x<=5808:print((t,u),5808-j-x,5808-j-max(x,h))
def two_dimensions():
 for u in (1,2,3):
  print('F nonzero low class',u)
  for h in (4,5):
   options=[]
   for ns in counts[2]:
    for n in set(permutations(ns)):
     if n[0]+n[1]not in (2,4):continue
     C=(0,u,h,h)
     a=[0]*8
     for i,t in enumerate(C):a[t]+=4-n[i]
     price=sum(n[i]*jcost(t)for i,t in enumerate(C))+lower(a)
     options.append((5808-3584-price,n))
   print(h,max(options),[n for x,n in options if x>=224])
if __name__=='__main__':
 one_dimension()
 two_dimensions()
