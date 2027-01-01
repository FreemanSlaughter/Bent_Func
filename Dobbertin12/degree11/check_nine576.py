"""Light hyperplanes at weight 576."""
from check_planes448 import wh
import numpy as np
def disjoint():
 rows=[]
 for r in range(4):
  z=np.arange(64);x=z%8;y=z//8
  f=1-2*((x==0)^(y==0)).astype(int)
  A=wh(f)
  g=wh(f*np.array([(-1)**int(a&b&((1<<r)-1)).bit_count() for a,b in zip(x,y)]))
  for j in range(64):
   if abs(g[j])!=20:continue
   h=g[j^z]
   if max((abs(h)+abs(A))[1:])<=16:rows.append((r,j,int(g[j])))
 assert rows==[(3,0,-20)]
 print('Disjoint triples',rows)
disjoint()
from itertools import combinations
from check_r10pairs import rank
def bits(d):return [1<<i for i in range(d)]
def terms(d):return [x|y for y in bits(d) for x in bits(d) if x<y]
def rows(q,d):return [sum(x^j for x in q if j&x) for j in bits(d)]
def pencil(d):
 A=terms(d);p=[3,12]
 maps=[]
 for b in range(1,16):maps.append((((b&5)<<1)^((b&10)>>1),b))
 for a in bits(d)[4:]:
  for b in bits(d):
   if b!=a:maps.append((a,b))
 reps=[]
 # Encode the action of each change on quadratic terms in the exterior algebra.
 X=[]
 for a,b in maps:
  t=[]
  for m in A:
   x,y=tuple(i for i in bits(d) if i&m)
   u=x^(b if x&a else 0)
   v=y^(b if y&a else 0)
   t.append(sum(1<<j for j,z in enumerate(A) if ((z&u).bit_count()*(z&v).bit_count()-(z&u&v).bit_count())%2))
  X.append(t)
 seen=set()
 for h in range(1<<len(A)):
  if h in seen:continue
  q=[m for j,m in enumerate(A) if h>>j&1]
  if rank(rows(q,d))!=4 or rank(rows(set(q)^set(p),d))!=4 or rank([1,2,4,8]+rows(q,d))!=d:continue
  orb=[h];seen.add(h)
  for k in orb:
   for t in X:
    r=0
    for i,b in enumerate(t):
     if k>>i&1:r^=b
    if r not in seen:seen.add(r);orb.append(r)
  reps.append((q,len(orb)))
 print(d,reps)
for d in [4,5,6]:pencil(d)
models=[('ab','cd','1'),
 ('ab','ab cd','a'),('ab','ab cd','e'),('ab','ac bd','e'),
 ('ab','ac de','b'),('ab','ac de','f'),('ab','cd ef','g'),
 ('ab','ac bd ef','0'),('ab','ac de fg','0'),
 ('ab cd','ab bc ad','0'),('ab cd','bc ae','0'),
 ('ab cd','ce af','0'),('ab cd','ab ef','0')]
z0=np.arange(2048)
v={s:(z0>>i)&1 for i,s in enumerate('abcdefgzu')}
v.update({'0':np.zeros_like(z0),'1':np.ones_like(z0)})
def value(s):
 return sum(np.prod([v[x]for x in term],axis=0)for term in s.split())%2
def words():
 for a,b,c in models:
  yield (v['z']*value(a)^v['u']*value(b)^v['z']*v['u']*value(c))
 yield value('1 a')*value('1 b')*value('1 c')^value('1 d')*value('1 e')*value('1 f')^v['u']*value('1 ad be cf')
def stats():
 spectra=[]
 for i,m in enumerate(words(),1):
  h=wh(1-2*m)
  assert h[0]==896
  assert max(abs(h[1:]))<1152
  spectra.append(tuple(sorted(abs(h[1:]))))
 assert len(set(spectra))==10
 print('Distinct absolute spectra',len(set(spectra)))
stats()
