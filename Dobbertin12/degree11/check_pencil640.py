"""Classify minimum-192 cubics at weight 640 with a zero nine-flat."""
import numpy as np
from collections import Counter
from check_planes448 import wh
from check_r10pairs import rank
from itertools import combinations,product
def masks(n):return [1<<i for i in range(n)]
def alt(S):
 terms=[i|j for i,j in combinations(S,2)]
 for w in range(1<<len(terms)):yield [m for h,m in enumerate(terms) if w>>h&1]
def rows(Q,d=9):
 return [sum(i^q for q in Q if q&i)for i in masks(d)]
def qkey(Q,S):
 d=len(S)
 M=rows(Q)
 if rank(M)<d:return
 A=[]
 for i in S:
  c=0
  for m in range(1,1<<d):
   q=0;r=0
   for j,v in enumerate(S):
    if m>>j&1:q^=M[v.bit_length()-1];r|=v
   if q==i:
    c=r;break
  assert c
  A.append(c)
 return A
def span(S):
 v={0}
 for a in S:v|={x^a for x in v}
 return v
def pair(r):
 p=[3,12]
 for s in range(0 if r==4 else 2,5):
  for S in [masks(s)]+([[1,4]] if s==2 else []):
   both=S+masks(4+r-s)[4:]
   seen=set()
   for q in alt(both):
    h=set(p)^set(q)
    if r==6 and rank(rows(h))!=6:continue
    if rank(rows(q))!=r:continue
    M=tuple(x&sum(S)for x in qkey(q,both)[:s])
    if M in seen:continue
    seen.add(M)
    yield s,S,p,q
def mask2(q):return ' '.join(''.join('abcdefghi'[i]for i in range(9)if x>>i&1)for x in q)
def gen(q,r):
 X=np.arange(512)
 return sum(((X&m)==m).astype(int)for m in q)%2
def pencils():
 for r in [4,6]:
  for s,S,p,q in pair(r):
   d=4+r-s
   a,b=gen(p,d),gen(q,d)
   if a.sum()>256:a^=1
   if b.sum()>256:b^=1
   y=a^b
   if r==4:
    U=span(rows(set(p)^set(q)))
    for l in range(0,(1<<d)+1):
     if l!=min(l^j for j in U) or l>=512:continue
     c=y^(np.bitwise_count(np.arange(512)&l).astype(int)%2)
     if c.sum()!=256:continue
     yield r,s,p,q,l,np.array([np.zeros(512,int),a,b,c]).T.ravel()
   else:
    for l in range(512):
     c=y^(np.bitwise_count(np.arange(512)&l).astype(int)%2)
     if c.sum()!=256:break
    y=c
    if y.sum()>256:y^=1
    yield r,s,p,q,l,np.array([np.zeros(512,int),a,b,y]).T.ravel()
models={'0': (11, [13, 49, 194, 770, 1027]), '1': (9, [11, 13, 49, 194, 262]), '2': (10, [13, 49, 194, 262, 515]), '3': (9, [13, 49, 74, 134, 259]), '4': (8, [7, 13, 14, 49, 194]), '5': (9, [13, 14, 49, 194, 259]), '6': (8, [11, 13, 49, 82, 134]), '7': (7, [11, 13, 26, 49, 70]), '8': (8, [13, 26, 49, 70, 131]), '9': (7, [7, 13, 14, 49, 82]), '10': (7, [13, 14, 35, 49, 82]), '11': (8, [13, 14, 49, 82, 131]), '12': (6, [7, 13, 26, 38, 49]), '13': (7, [13, 26, 38, 49, 67]), '5b': (9, [13, 49, 82, 134, 259]), '11b': (7, [13, 14, 26, 38, 49, 67]), '12b': (7, [13, 14, 49, 50, 67])}
models.update({'19b':(8,[13,14,26,38,49,194]),'15':(10,[13,14,49,386,578]),'16':(10,[13,49,194,274,518]),'17':(9,[13,49,82,138,262]),'18':(9,[13,26,49,194,262]),'19':(8,[13,42,49,82,134])})
def word(d,M):
 x=np.arange(2048)
 return sum(((x&m)==m).astype(int)for m in M)%2
def signature(f):
 H=wh(1-2*f)
 assert f.sum()==640
 return ((1280-abs(H[1:]).max())//4, tuple(sorted(Counter(abs(H)).items())),tuple(sorted(Counter(wh(H**2)).items())))
def desc(Q):
 I=[a for a,row in zip(masks(9),rows(Q))if row]
 M=qkey(Q,I)
 K={}
 for b in span(I):
  v=0
  for i,a in enumerate(I):
   if b&a:v^=M[i]
  K[b]=v
 return I,K
def equiv(x,y):
 r,s,p,q,l,f=x
 t,w,u,v,m,g=y
 if r!=t or w!=s:return False
 P,Q=map(desc,(p,q))
 PP,QQ=map(desc,(u,v))
 R=span(rows(set(u)^set(v)))
 S=sorted(set(P[0])&set(Q[0]))
 def go(b,F):
  if not b:
   if r==6:return True
   h=l&(1<<(8-s))
   if h:return bool(m&h)
   for z in set(p)^set(q):h^=F[z&-z]&F[z^(z&-z)]
   for z in F:
    if l&z:h^=F[z]
   return h^m in R
  z=b[0]
  pairs=[(X,Y)for X,Y in ((P,PP),(Q,QQ))if z in X[0]]
  for a in pairs[0][1][1]:
   if any(a not in Y[1] for X,Y in pairs) or a in span(F.values()):continue
   if any(((X[1][z]&k).bit_count()^(Y[1][a]&v).bit_count())&1
          for X,Y in pairs for k,v in F.items()if k in X[0]):continue
   F[z]=a
   if go(b[1:],F):return True
   del F[z]
  return False
 B=S+[b for b in P[0] if b not in S]
 if r==4:B+=[b for b in Q[0]if b not in S]
 return go(B,{})
def data(f):
 z=np.arange(1,512)
 p,q,r=(f[h::4]for h in (1,2,3))
 y=np.arange(512)
 a,b=[],[]
 for H,L in ((p,a),(q,b)):
  for i,j in combinations(masks(9),2):
   if H[0]^H[i]^H[j]^H[i|j]:L.append(i|j)
 vals=p^q^r
 l=sum(i for i in masks(9) if vals[i]^vals[0])
 assert not (vals^vals[0]^(np.bitwise_count(l&y).astype(int)%2)).any()
 s=len(set(desc(a)[0])&set(desc(b)[0]))
 return rank(rows(b)),s,a,b,l,f
def zeros(f):
 H=wh(1-2*f)
 return [(a,b,u,v)for a,b in combinations(np.flatnonzero(H),2)if a and b<a^b
         for u,v in product((1,-1),repeat=2)if H[0]+u*H[a]+v*H[b]+u*v*H[a^b]==2048]
if __name__=='__main__':
 D={i:data(word(*M)) for i,M in models.items()}
 signs={i:signature(row[-1]) for i,row in D.items()}
 assert len(set(signs.values()))==len(models)-2 and signs['19']==signs['19b'] and signs['5']==signs['5b']
 for i,u in (('5',2),('5b',0)):
  r,s,p,q,l,f=D[i]
  assert zeros(f)==[(1,2,1,1)]
  I=set(desc(p)[0])&set(desc(q)[0])
  for Q in [p,q]:assert rank([a&sum(I)for a in (desc(Q)[1][z]for z in I)])==u
 for i,u in [('19',2),('19b',4)]:
  r,s,p,q,l,f=D[i]
  assert zeros(f)==[(1,2,1,1)]
  for Q in [q,sorted(set(p)^set(q))]:assert rank([desc(Q)[1][z]&15 for z in masks(4)])==u
 C=Counter()
 for row in pencils():
  sig=signature(row[-1])
  if sig[0]==128:C['smaller']+=1;continue
  assert sig[0]==192
  names=[i for i in models if signs[i]==sig]
  found=False
  for i in names:
   r,s,p,q,l,f=D[i]
   if equiv(row,D[i]) or (r==4 and equiv(row,(r,s,q,p,l,f))):
    C[i]+=1;found=True;break
  if not found:print(names,row[:-1])
  assert found
 print(sum(C.values()),C)
 assert len(C)==24 and sum(C.values())==157
