"""Input from check_uvline.cpp. Costs are integers in units 1/504."""
from collections import defaultdict, Counter
from itertools import product
import sys

def wd(i):return 64-(64>>i)
table=defaultdict(list)
def entry(a,b,c,d,e):
 W=[0,8,12,16]
 table[tuple(sorted((a,b,c)))].append((W[d],W[e]))
def Jbase(V,h,j):
 I=[t[0]for t in V];K=[t[1]for t in V]
 def fixed(b):
  if b==0:
   w=sum(map(wd,I))//8
   w=max(w,16)
   if h==1:
    i=max(I)
    if i==1:w=max(w,22)
    if i==3 and 0 in K:w=max(w,30)
   if h==2:
    t=sorted(i for i in I if i)[::2]
    if t==[1,1,1]:w+=4
   return w
  w=32+wd(I[b])//4
  if I[b]:
   if h<=2:
    if I[b]==1:w+=3
    if I[b]==3 and K[b]==0:w+=1
   return w
  if h<2:return 40
  trio=tuple(sorted(4*i+k for i,k in V if i)[::2])
  return 32+min(y for x,y in table[trio])//2
 return fixed(j)+fixed(4+j)
def test(j,k,ja,fa,*z):
 V=[(0,3)]+[divmod(x,4) for x in z]
 I=[t[0]for t in V];K=[t[1]for t in V]
 h=4-I.count(0).bit_length()
 def look(msk=-1):
  # After adding Q to two generators, change the reference form if needed.
  t=[]
  for b in [1,2,3]:
   shift= (b!=k) ^ (msk>0 and b!=msk)
   if msk<0:i,l=(K[b],I[b]) if shift else V[b]
   else:
    i=K[b]if shift else I[b]
    c=b^msk^4
    l=K[c] if shift^(K[msk^4]==3) else I[c]
   t.append(4*i+l)
  return tuple(sorted(t))
 c=0
 if not table[look()]:return None
 c0=min(x for x,y in table[look()])
 if max(x for x,y in table[look()])==0:
  c=min(y for x,y in table[tuple(sorted((12,4*I[4]+K[4],4*K[4]+I[4])))] )
 for p in range(4):
  i,l=V[p+4]
  if (i==3 and l<=1) or (l==3 and i<=1):
   if not table[look(p)]:return None
   c=max(c,min(y for x,y in table[look(p)]))

 jmin=max(ja,504*Jbase(V,h,j))
 i,l=V[4+k]
 beta=128*(2**i+2**l)-16*4**l
 paired=min(126*e+max(126*c,108*c+9*(1152-18*e-beta)) for e in range(c,129,2))
 gamma=128*((1<<I[4])+(1<<K[4]))
 gamma=min(gamma,32*sum((1<<i)+(1<<l) for i,l in V[4:]))
 ranks=tuple(I[b] if b==k else K[b] for b in (1,2,3))
 weights=[(wd(i),64,128-wd(i)) for i in ranks]
 sizes={128-sum(t)//2 for t in product(*weights) if min(t)>=0 and 2*max(t)<=sum(t)<=256}
 d0=min(y for x,y in table[tuple(sorted((12,4*I[4]+K[4],4*K[4]+I[4])))] )
 def affine(s,e):
  return 126*(128-s)+252*e+max(126*c0,108*c0+9*(18*s-36*e-gamma))
 # The optimum lies at 0, or at an integer adjacent to the two lines' intersection.
 def best(s):
  low=d0 if s==128 else 0
  mid=(18*s-gamma-2*c0)//36
  return min(affine(s,e)for e in [low,max(low,mid),max(low,mid+1)])
 pa=min(best(s) for s in sizes)
 need=jmin+max(fa+108*c0,504*16+paired+pa)
 if need<=3128*18:
  return (j,k,*[10*i+l for i,l in V[1:]],c0,c,jmin,paired,pa,3128*18-need)

if __name__=='__main__':
 counts=Counter();left=[]
 for l in sys.stdin:
  if l.startswith('row '):
   a=list(map(int,l.split()[1:]))
   counts[tuple(a[:2])]+=1
   result=test(*a)
   if result:left.append(result)
  else:entry(*map(int,l.split()))
 assert counts=={(0,1):1034,(1,1):59,(1,2):37}
 print('varying uv, d=1 before:',sorted(counts.items()))
 print('remaining',len(left))
 print('J F | seven pairs | c0 c J paired affine margin')
 for row in sorted(left):print(*row)
