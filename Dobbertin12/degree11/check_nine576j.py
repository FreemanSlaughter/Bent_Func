"""Degree-nine, weight 576, class J. See nine576j.md. Needs NumPy >= 2."""
from check_planes448 import wh, bits
from check_r10pairs import rank, sq
from functools import cache
from itertools import combinations, product
from collections import Counter
import numpy as np

x=np.arange(128)
T=(((x%8)==0)*1)^((((x>>3)%8)==0)*1)^((x>>6)*(1^(np.bitwise_count(x&(x>>3)&7)&1)))
def span(b):
 u=[0]
 for i in b:u.extend([a^i for a in u])
 return u
def spaces(j,N=128,b=[],u=[0]):
 if len(b)==j:
  yield tuple(b),u
  return
 for i in range(1 if not b else b[-1]+1,N):
  if all(i<(i^z) for z in u[1:]):yield from spaces(j,N,b+[i],u+[z^i for z in u])
def cosets(v,n=128):
 seen=set()
 for i in range(n):
  if i not in seen:
   u=[z^i for z in v];seen.update(u)
   yield u
def transforms():
 for i,j in product(range(3),repeat=2):
  if i!=j:yield x^(((x>>i)&1)<<j)^(((x>>(3+j))&1)<<(3+i))
 yield (x&64)|((x&7)<<3)|((x&56)>>3)
trans=list(transforms())
def code(w):
 z=tuple(sorted(w))
 return sum(1<<j for j in z)
edges=[(i,j)for i in range(7)for j in range(i)]
def ext(x,y):
 return sum((((x>>i&y>>j)^(x>>j&y>>i))&1)<<a for a,(i,j)in enumerate(edges))
der=[]
for i in range(7):
 z=1<<i
 f=0
 for w in [7,56,73,82,100]:
  if w&z:f^=ext((w^z)&(z-w), (w^z)^((w^z)&(z-w)))
 der.append(f)
def red(b):
 d={}
 def r(x):
  for i in range(21):
   if x>>i&1:x^=d.get(i,0)
  return x
 for x in der+[ext(int(i),1<<j) for i in b for j in range(7)]:
  x=r(x)
  if x:d[(x&-x).bit_length()-1]=x
 return r, [1<<j for j in range(21) if j not in d]
def reps(l,ts):
 seen=set()
 for b,h in spaces(l):
  if code(h) in seen: continue
  paths={code(h):x}
  seen.add(code(h));q=[h];stab=[]
  for a in q:
   p0=paths[code(a)]
   for p in ts:
    u=list(map(int,p[a]));c=code(u)
    if c not in seen:paths[c]=p[p0];seen.add(c);q.append(u)
    else: stab.append(np.argsort(paths[c])[p[p0]])
  r,cols=red(b)
  maps=set()
  for p in set(tuple(s)for s in stab):
   mat=tuple(r(ext(int(p[1<<edges[j][0]]),int(p[1<<edges[j][1]]))) for j in range(21) if 1<<j in cols)
   maps.add(mat)
  done=set()
  for g in span(cols):
   if g in done:continue
   done.add(g);q=[g]
   for v in q:
    for A in maps:
     y=0
     for i,c in enumerate(cols):
      if c&v:y^=A[i]
     if y not in done:q.append(y);done.add(y)
   yield b,g
  assert len(done)==1<<len(cols)
 assert len(seen)==[1,127,2667,11811,11811][l]
def allreps():
 for l in range(5):
  for b,g in reps(l,trans):
   for k in range((4-l)//2+1):
    if l+2*k>=2:yield k,b,g
def word(k,b,g):
 t=np.arange(2048)
 q=T[t%128].copy()
 for j,(a,c) in enumerate(edges):
  if g>>j&1:q^=t>>a&t>>c&1
 for j,u in enumerate(b):q^=(np.bitwise_count(t&u).astype(int)&(t>>(7+j))&1)
 for j in range(k):
  w=7+len(b)+2*j;q^=t>>w&t>>(w+1)&1
 return q
def cap(q):
 a=np.sort(abs(wh(1-2*q)))[::-1].cumsum()
 b=np.arange(308)
 d=254+2*((3*b+3)//8)
 return (a[1023+d//2]-128*(32+d))//96
def cuts():
 for b,u in spaces(4):
  cs=list(cosets(u))
  zeros=[j for j,c in enumerate(cs) if T[c].sum()==0]
  if zeros:yield tuple(b),cs,zeros
def basis():
 bs=[];v=[]
 for b,c,z in cuts():
  bs.append([g[0] for g in c]);v.append(b+(128,256,512,1024))
 return np.array(bs),np.array(v)
D,U=basis()
I,J=np.tril_indices(8,-1)
Z0=D[:,:,None]
Z1=U[:,None,:]^Z0
Z2=(U[:,None,I]^U[:,None,J])^Z0
def pols(q):
 t=q[Z1]
 return (t[:,:,I]^t[:,:,J]^q[Z2]^q[Z0]).dot(1<<np.arange(28))

@cache
def half(h):
 rows=[0]*8
 while h:
  j=(h&-h).bit_length()-1
  a,b=int(I[j]),int(J[j])
  rows[a]^=1<<b
  rows[b]^=1<<a
  h&=h-1
 return rank(rows)//2
def ranks(p):
 return np.array([half(int(h)) for h in p.flat]).reshape(p.shape)
weights=[0,16,24,28,30]+list(range(32,100,2))
def possible(i,a,d):
 if i==4:
  x,y=sorted((2*a,2*d))
  return (y in (92,108) or y>=112) if x==0 else (x+y>=124 or (x,y) in ((32,80),(32,88),(56,64)))
 return 128*(a+d)-a*d>=128*[0,0,16,32][i]
def wmin(i,a):
 return next(d for d in weights if possible(i,a,d))
mn=np.array([[wmin(i,a) for a in weights] for i in range(5)])
@cache
def mincost(t):
 return np.array(tuple(int(x) for x in t))@mn
def table(r):
 h=sorted(Counter(tuple(x) for x in (r[:,:,None]==np.arange(5)).sum(1)).items())
 return np.array([mincost(a) for a,_ in h]),np.array([k for _,k in h])
def cutbounds(r):
 M,A=table(r)
 C=np.arange(48,302,2)
 assert np.all(M[:,-1]==0)
 idx=(M[:,:,None]<=C).argmax(1)
 B=np.array(weights)[idx]
 return C,np.maximum(B.max(0),(A@B+97)//98)
@cache
def div(h):return frozenset(sq({int(1<<i)|int(1<<j) for k,(i,j) in enumerate(zip(I,J)) if h>>k&1}))
@cache
def rk(g,j=1):
 return rank([sum(1<<(m|h) for h in g if not h&m) for m in range(1,256) if m.bit_count()==j])
def simple(g):
 if rk(g)<8:return True
 if rk(g,2)!=12:return False
 cnt=0
 for v in range(1,256):
  d=set()
  for h in g:
   for y in bits(h&v):d^={h^y}
  cnt+=rk(frozenset(d))==5
 return cnt==30
def good(P):
 G=list(map(div,P))
 if any(rk(a^b)<=4 for a,b in combinations(G,2)):return False
 return any(all(not simple(G[i]^G[i^m])for i in range(8)if i<(i^m)) for m in range(1,8))

def verify():
 assert T.sum()==36
 # All 525 zero flats and their multiplicities.
 H=list(cuts())
 assert len(H)==525 and all(len(z)==1 for b,c,z in H)
 ct=Counter(i for b,c,z in H for i in c[z[0]])
 assert Counter(ct.values())=={87:56,98:36}
 assert len(list(spaces(4)))==11811
 # The generators act on covectors. Check the corresponding primal maps.
 for p in trans:
  a=sum(((np.bitwise_count(x&p[1<<j]).astype(int)&1)<<j)for j in range(7))
  assert np.array_equal(T,T[a])
 total=[0]*4
 maxc=0
 for k,b,g in allreps():
  total[0]+=1
  q=word(k,b,g)
  cap0=cap(q)
  assert cap0[0]<302 and np.all(np.diff(cap0)<=0)
  if cap0[0]<48:continue
  total[1]+=1
  p=pols(q)
  r=ranks(p)
  Cc,Bb=cutbounds(r)
  cc=Cc[cap0[np.minimum(307,Bb)]>=Cc]
  if not len(cc):continue
  total[2]+=1
  if cc[-1]<112:
   assert any(len(set(map(div,row)))==8 for row in p)
   continue
  total[3]+=1
  maxc=max(maxc,int(cc[-1]))
  assert cc[-1]<160
  assert any(good(p[j]) for j in np.where(np.all(r==4,axis=1))[0])
 print('J records, spectral, section and final counts',total,'last c cap',maxc)
 assert total==[1153,806,304,23] and maxc==152
if __name__=='__main__':verify()
