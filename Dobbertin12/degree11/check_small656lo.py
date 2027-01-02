"""Minimum-128 classes at weight 656. See small656lo.md."""
import numpy as np
from check_planes448 import wh
from check_r10pairs import rank
from collections import Counter
from functools import cache
from itertools import product
from pathlib import Path
import sys,subprocess
import ctypes as ct
W=656
BASE=7*W//16+1
assert BASE==288
# Coordinates from the low bit: x1,u,x2,x3,y1,...,y7.
models={'S1':(11,[13,50,194,259,518,1034,2]),
        'S2':(10,[13,50,194,770,7,11,14,2]),
        'S3':(11,[13,50,194,770,1027,14,2])}
LOW=15
def word(d,M):
 x=np.arange(1<<d)
 return sum(((x&m)==m).astype(int) for m in M)%2
def full(d,M):
 return word(d,M)[np.arange(2048)%(1<<d)]
def invariants(f):
 H=wh(1-2*f)
 A=wh(H.astype(np.int64)**2)//2048
 return tuple(sorted(Counter(abs(H).tolist()).items())),tuple(sorted(Counter(A.tolist()).items()))
def sections(f):
 """Weights of all hyperplane sections, by brute force on the Walsh side."""
 H=wh(1-2*f);w=int(f.sum())
 w0=(1024-(H[0]+H[1:])//2)//2
 return np.concatenate([w0,w-w0])
def zero_flats(f):
 H=wh(1-2*f);Z=[]
 for a in range(1,2048):
  for b in range(a+1,2048):
   if (a^b)<b:continue
   for A,B in product((1,-1),repeat=2):
    if H[0]+A*H[a]+B*H[b]+A*B*H[a^b]==2048:Z.append((a,b,int(A<0),int(B<0)))
 return Z
def triples(f,Z):
 x=np.arange(2048);out=Counter()
 for a,b,u,v in Z:
  lab=((np.bitwise_count(x&a).astype(int)&1)^u)+2*((np.bitwise_count(x&b).astype(int)&1)^v)
  t=tuple(sorted(int(f[lab==i].sum())for i in range(4)))
  assert t[0]==0
  out[t[1:]]+=1
 return dict(out)
def classify():
 keys={}
 for name,(d,M) in models.items():
  f=full(d,M)
  assert f.sum()==W
  # Brute-force weight of the light section u=0 and of all hyperplanes.
  x=np.arange(2048)
  assert f[(x&2)==0].sum()==128
  s=sections(f)
  assert s.min()==128 and s.max()==528 and max(abs(wh(1-2*f)[1:]))==2*W-4*128
  assert (s==128).sum()==1
  Z=zero_flats(f)
  # Exactly seven zero nine-flats, all inside the light hyperplane u=0.
  assert len(Z)==7
  for a,b,u,v in Z:
   flat=((np.bitwise_count(x&a).astype(int)&1)==u)&((np.bitwise_count(x&b).astype(int)&1)==v)
   assert flat.sum()==512 and not f[flat].any() and not (x[flat]&2).any()
  keys[name]=invariants(f)
  print(name,'weight',int(f.sum()),'minimum section',int(s.min()),'zero nine-flats',len(Z),triples(f,Z))
 assert len(set(keys.values()))==3
 # Random words x1x2x3+uG with a quadratic G and weight 656 fall in the three classes.
 rng=np.random.default_rng(656128)
 x=np.arange(2048)
 mons=[m for m in range(2048) if m&2 and (m^2).bit_count()<=2]
 assert len(mons)==1+10+45
 inv={v:k for k,v in keys.items()}
 hits=Counter();tried=0
 while sum(hits.values())<300:
  tried+=1
  c=rng.integers(0,2,len(mons))
  f=((x&13)==13).astype(int)
  for m,e in zip(mons,c):
   if e:f^=((x&m)==m)
  if f.sum()!=W:continue
  key=invariants(f)
  assert key in inv
  hits[inv[key]]+=1
 assert len(hits)==3
 print('Random words of weight 656 through x1x2x3:',tried,'tried,',dict(sorted(hits.items())))
@cache
def Tv(i):
 d,M=models[i];N=1<<d
 x=np.arange(N)
 r=word(d,M)
 Z=[(a,2,1^(a.bit_count()&1),0) for a in [1,4,5,8,9,12,13]]
 gens=[]
 for t in range(1,N):
  D=(r^r[t^x]); z=wh(D)
  if not z[0]:continue
  for a in np.flatnonzero(abs(z)==z[0])[1:]:
   if (a&~LOW) and (t&LOW):continue
   gens.append((t,int(a)))
 return d,M,Z,gens,r
def block(d,low=LOW):
 r=0;m=0
 for i in range(d):
  for j in range(i):
   if not ((low>>i|low>>j)&1):m|=1<<r
   r+=1
 return m
def cuts(d,Z,r):
 X=[]
 for a,b,u,v in Z:
  y,x=[],[]
  for m in range(2048):
   c=(((m&a).bit_count()^u)%2)+2*(((m&b).bit_count()^v)%2)
   if not m&(2048-(1<<d)): x.append(c)
   if c==u+2*v and rank(y+[m])>len(y):y.append(m)
  assert len(y)==9
  X.extend(y)
  for j in range(4):
   z=x.index(j)
   T=lambda a:r[(a^z)%len(r)]
   if j==0:assert not any(T(h) for h in range(len(r)) if x[h^z]==0)
   for h in y:
    X.append(sum(int(T(0)^T(h)^T(k)^T(h^k))<<ii for ii,k in enumerate(y)))
 return np.array(X,np.int32)
def data(path):
 for line in path.read_text().splitlines():
  a,b,c=line.split(':')
  k,g,*v=map(int,a.split())
  f=tuple(tuple(map(int,w.split('.')))for w in b.split())
  t=tuple(tuple(map(int,l))for l in c.split())
  yield f,t,k,g,tuple(v)
@cache
def budget(f,base):
 """Upper bounds for b and e=3c+4z1 at each even d0 from base (base+1 if odd)."""
 hs=np.cumsum([16*x for x,n in f for i in range(n)]+[0]*2048)
 d=np.arange(base+base%2,700,2)
 v=hs[1023+d//2]*4//128-128-4*d
 ok=v>=144
 assert not ok[-1] and np.all(np.diff(v)<=0)
 return (4*(d[ok]-base))//3,v[ok]
def test(d,Y,args,base,nc=4):
 f,t,k,g,v=args;n=len(t)
 X=np.zeros((n,65),np.int32)
 uz=np.array([*v,0,0,0,0,0],np.int32)
 rt=np.array(t,np.int32)
 lib.forms(n,k,d,ct.c_uint64(g),ct.c_void_p(Y.ctypes.data),ct.c_void_p(uz.ctypes.data),ct.c_void_p(rt.ctypes.data),ct.c_void_p(X.ctypes.data))
 b,c=budget(f,base)
 l=np.minimum.accumulate(X,axis=1)
 m=np.array([2*np.searchsorted(-z,-c)for z in l])
 m[m>=130]=999
 a=np.maximum(np.max(m,0),(np.sum(m,0)+nc-1)//nc)
 return int((a-b).min()) if len(b) else None
def generate(gen,path,d0,d,M,G,extra,Z,nsel=12,cap=512):
 vals=[d0,block(d),nsel,cap,d,len(M),*M,len(G),*sum(map(list,G),[]),len(extra),*sum(map(list,extra),[]),len(Z),*sum(map(list,Z),[])]
 with path.open('w') as out:
  result=subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=out,stderr=subprocess.PIPE)
 return tuple(map(int,result.stderr.splitlines()[-1].split()[-2:]))
def run(i,gen,folder):
 d,M,Z,G,T=Tv(i)
 assert set(tuple(sorted((a,b,a^b))) for a,b,*_ in Z)=={tuple(sorted((2,j,2^j))) for j in (1,4,5,8,9,12,13)}
 total,expected=generate(gen,folder/(i+'.out'),BASE,d,M,G,[],Z)
 Y=cuts(d,Z,T)
 cnt=passed=surv=0;margin=999
 for args in data(folder/(i+'.out')):
  cnt+=1
  m=test(d,Y,args,BASE)
  if m is None:continue
  passed+=1
  margin=min(margin,m)
  surv+=m<=0
 assert cnt==expected
 print(i,total,cnt,passed,surv,'least excess of the required b',margin,flush=True)
 return total,cnt,passed,surv
def signature(q,Z):
 """Spectrum and sorted half-rank lists of a phase, computed from its restrictions."""
 H=abs(wh(1-2*q))
 assert not (H%16).any()
 f=tuple((int(a)//16,int(n)) for a,n in sorted(Counter(H.tolist()).items(),reverse=True) if a)
 top=np.sort(H)[::-1][:1024+BASE//2].sum()//16
 x=np.arange(2048);t=[]
 for a,b,u,v in Z:
  lab=((np.bitwise_count(x&a).astype(int)&1)^u)+2*((np.bitwise_count(x&b).astype(int)&1)^v)
  t.append(tuple(9-int(max(abs(wh(1-2*q[lab==j])))).bit_length()+1 for j in range(4)))
 return int(top)>=8*(32+BASE+36),(f,canon(t,Z))
def canon(t,Z):
 """Translating the odd half by s shifts the labels of the cut (a,b) by (a.s,b.s)."""
 best=None
 for s in range(16):
  r=tuple(sorted(tuple(row[j^((a&s).bit_count()&1)^(2*((b&s).bit_count()&1))] for j in range(4)) for row,(a,b,u,v) in zip(t,Z)))
  if best is None or r<best:best=r
 return best
def spot(i,folder,n=400):
 """Random phases lie in orbits whose invariants occur in the cover."""
 d,M,Z,G,T=Tv(i)
 known={(f,canon(t,Z)) for f,t,k,g,v in data(folder/(i+'.out'))}
 rng=np.random.default_rng(1000+d+len(M))
 x=np.arange(2048);f0=full(d,M);seen=set();used=0
 pairs=[(a,b) for a in range(11) for b in range(a)]
 for _ in range(n):
  q=f0.copy()
  for (a,b),e in zip(pairs,rng.integers(0,2,55)):
   if e:q^=x>>a&x>>b&1
  ok,key=signature(q,Z)
  if not ok:continue
  used+=1
  assert key in known
  seen.add(key)
 print(i,'random phases',n,'passing the preliminary test',used,'distinct invariants',len(seen),'of',len(known))
def regression(gen,folder):
 """The generator and cost pipeline reproduce the thirteen recorded rows at weight 640."""
 import check_small640 as old
 recorded={'00':(21,12,12,1),'01':(144,89,89,2),'02':(814,570,559,2),'03':(1361,1276,1261,0),
           '10':(84,51,51,3),'11':(837,518,514,11),'12':(3655,2709,2637,5),
           '20':(766,477,477,16),'21':(7696,5197,5123,63),'22':(28946,26278,25582,9),
           '30':(2225,1469,1462,61),'31':(19041,15124,15048,354),'13':(2742,2676,2631,0)}
 for i,row in recorded.items():
  d,M,Z,G,r=old.Tv(i)
  N=1<<d;swaps=[]
  for a in (0,2,3):
   for b in (0,2,3):
    if b>=a:continue
    for p in range(4,d):
     for s in range(4,p+1):
      m=list(range(d));m[a],m[b]=m[b],m[a];m[p],m[s]=m[s],m[p]
      y=np.zeros(N,int)
      for j in range(d):y|=((np.arange(N)>>m[j])&1)<<j
      if (r[y]==r).all():swaps.append([1<<m[j] for j in range(d)]+[0])
  total,expected=generate(gen,folder/('old'+i+'.out'),268,d,M,G,swaps,Z)
  Y=old.cuts(i)
  cnt=passed=surv=0
  for args in data(folder/('old'+i+'.out')):
   cnt+=1
   m=test(d,Y,args,281)
   if m is None:continue
   passed+=1
   surv+=m<=0
  assert cnt==expected and (total,cnt,passed,surv)==row
  print('640 regression',i,'core bits',d,total,cnt,passed,surv,flush=True)
if __name__=='__main__':
 gen,path,out=sys.argv[1:]
 lib=ct.CDLL(path)
 folder=Path(out)
 classify()
 regression(gen,folder)
 rows0=[run(i,gen,folder) for i in models]
 assert all(r[3]==0 for r in rows0)
 assert rows0==[(297056,293358,293358,0),(5004,4582,4582,0),(13255,12913,12913,0)]
 for i in models:spot(i,folder)
