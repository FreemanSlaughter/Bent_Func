"""Minimum-128 models at weight 640. See small640.md."""
import numpy as np
from check_planes448 import wh
from collections import Counter,defaultdict
def rows():
 for kind in (1,2):
  for k in (range(4) if kind==1 else range(1,3)):
   extra=k+(kind==1)
   for t in range(1+(7-extra)//2):
    d=4+2*t+extra
    if kind==1:j=d-1
    if kind==2:j=[0,2,3][k]
    yield f'{kind}{k}{t}',d,[13,(1<<j)|2]+[a|(1<<(4+i))|2 for i,a in enumerate([1,4,8][:k])]+[2|(3<<(4+k+2*i)) for i in range(t)]
def word(d,M):
 x=np.arange(2048)
 return sum(((x&m)==m).astype(int) for m in M)%2
def key(T):
 W=abs(wh(1-2*T))
 return tuple(sorted(Counter(W).items()))

from itertools import combinations
from functools import cache
from check_r10pairs import rank
from pathlib import Path
import sys,subprocess
import ctypes as ct
models={}
for name,d,M in rows():
 d=d-(name[0]=='1')
 models[name[1:]]=(d,[M[0],*M[2:]])
@cache
def Tv(i):
 d,M=models[i];N=1<<d
 x=np.arange(N)
 r=word(d,M)[:N]
 Z=[(a,2,1^(a.bit_count()&1),0) for a in [1,4,5,8,9,12,13]]
 gens=[]
 for t in range(1,N):
  if t&2: continue
  D=(r^r[t^x]); z=wh(D)
  if not z[0]:continue
  for a in np.flatnonzero(abs(z)==z[0])[1:]:
   if a>=16 and t%16:continue
   gens.append((t,int(a)))
 return d,M,Z,gens,r
Tdim={i:Tv(i)[0] for i in models}
def data(name):
 for line in (folder/(name+'.out')).read_text().splitlines():
  a,b,c=line.split(':')
  k,g,*v=map(int,a.split())
  f=tuple(tuple(map(int,word.split('.')))for word in b.split())
  t=tuple(tuple(map(int,l))for l in c.split())
  yield f,t,k,g,tuple(v)
def coverage(i):
 d,M,Z,G,r=Tv(i);x=np.arange(1<<d)
 R=np.array([((np.bitwise_count(x&a)%2)==u)&((np.bitwise_count(x&b)%2)==v) for a,b,u,v in Z],int)
 return R
nc={i:4 for i in models}
def cuts(i):
 d,M,Z,G,r=Tv(i);X=[]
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
   for h in y:
    X.append(sum(int(T(0)^T(h)^T(k)^T(h^k))<<ii for ii,k in enumerate(y)))
 return np.array(X,np.int32)
Y={i:cuts(i) for i in models}
@cache
def budget(f):
 hs=np.cumsum([16*x for x,n in f for i in range(n)]+[0]*2048)
 d=np.arange(282,700,2)
 v=hs[1023+d//2]*4//128-128-4*d
 ok=v>=144
 assert not ok[-1] and np.all(np.diff(v)<=0)
 return (4*(d[ok]-281))//3,v[ok]
def test(i,args):
 f,t,k,g,v=args;n=len(t)
 X=np.zeros((n,65),np.int32)
 uz=np.array([*v,0,0,0,0,0],np.int32)
 rt=np.array(t,np.int32)
 lib.forms(n,k,Tdim[i],ct.c_uint64(g),ct.c_void_p(Y[i].ctypes.data),ct.c_void_p(uz.ctypes.data),ct.c_void_p(rt.ctypes.data),ct.c_void_p(X.ctypes.data))
 b,c=budget(f)
 l=np.minimum.accumulate(X,axis=1)
 m=np.array([2*np.searchsorted(-z,-c)for z in l])
 m[m>=130]=999
 a=np.maximum(np.max(m,0),(np.sum(m,0)+nc[i]-1)//nc[i])
 ok=b>=a
 return a[ok],b[ok],c[ok],m[:,ok],X

def run(i,name,gen,folder):
 d,M,Z,G,T=Tv(i)
 N=1<<d
 assert len(Z)==7 and nc[i]==4
 assert set(tuple(sorted((a,b,a^b))) for a,b,*_ in Z)=={tuple(sorted((2,j,2^j))) for j in (1,4,5,8,9,12,13)}
 vals=[d,len(M),*M,len(G),*sum(map(list,G),[]),len(Z),*sum(map(list,Z),[])]
 with (folder/(name+'.out')).open('w') as out:
  result=subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=out,stderr=subprocess.PIPE)
 total,expected=map(int,result.stderr.splitlines()[-1].split()[-2:])
 cnt=passed=surv=0
 for args in data(name):
  f,t,k,g,v=args
  cnt+=1
  if not len(budget(f)[0]):continue
  passed+=1
  a,b,c,m,X=test(i,args)
  surv+=len(a)>0
  if len(a):
   assert f==((4,1024),) and 2 in v and all(row==(3,3,3,3)for row in t)
   # The restricted quadratic on the seven y bits has rank two.
   x=np.arange(2048)
   q=T[x%N].copy()
   for j,(r,s) in enumerate(zip(*np.tril_indices(d,-1))):
    if g>>j&1:q^=x>>r&x>>s&1
   for j in range(k):q^=x>>(d+2*j)&x>>(d+2*j+1)&1
   for j,r in enumerate(v):q^=x>>(d+2*k+j)&np.bitwise_count(x&r).astype(int)&1
   for j in [0,2]:assert max(abs(wh(1-2*q[j::16])))==64
 assert cnt==expected
 print(name,total,cnt,passed,surv,flush=True)
 return total,cnt,passed,surv

def classify():
 signatures=set()
 for name,d,M in rows():
  f=word(d,M)
  assert f.sum()==640 and max(abs(wh(1-2*f)[1:]))==768
  H=wh(1-2*f)
  periods=int((wh(H**2)==2**22).sum())
  # Dimension of the image of contraction by the cubic part.
  top=[x for x in M if x.bit_count()==3]
  r=rank([sum(1<<(x^(1<<j)) for x in top if x>>j&1) for j in range(11)])
  signatures.add((key(f),periods,r))
 assert len(signatures)==19
 print("Distinct minimum-128 classes",len(signatures))

if __name__=='__main__':
 gen,path,out=sys.argv[1:]
 lib=ct.CDLL(path)
 folder=Path(out)
 classify()
 rows0=[run(i,i,gen,folder) for i in models]
 assert rows0==[(21, 12, 12, 1), (144, 89, 89, 2), (814, 570, 559, 2), (1361, 1276, 1261, 0), (84, 51, 51, 3), (837, 518, 514, 11), (3655, 2709, 2637, 5), (766, 477, 477, 16), (7696, 5197, 5123, 63), (28946, 26278, 25582, 9), (2225, 1469, 1462, 61), (19041, 15124, 15048, 354), (2742, 2676, 2631, 0)]
