"""Spectral records and section costs for classes A to E. See phase608.md."""
from functools import cache
import ctypes as ct
import sys, subprocess
from pathlib import Path
import numpy as np
from itertools import combinations,product
from check_planes448 import wh
from check_r10pairs import rank
models=[('ab','cd ef','1'),('ab','ab cd ef','g'),('ab','ac bd ef','g'),('ab','ac de fg','h'),('ab','cd ef gh','i')]
@cache
def Tv(i):
 a,b,c=models[i];d=ord(max(a+b+c))-94
 assert 8<=d<=11
 v={s:(1<<(k+2)) for k,s in enumerate('abcdefghi')}
 v.update({'1':0})
 M=[sum(v[h]for h in w)+2**t for t,h in enumerate((a,b))for w in h.split()]
 if c!='0':M.append(3|v[c])
 N=1<<d
 x=np.arange(N)
 r=sum(((x&m)==m).astype(int) for m in M)%2
 H=wh(1-2*r)
 assert H[0]*2048//N==832
 Z=[]
 for a,b in combinations(np.flatnonzero(H),2):
  if a==0 or b>a^b:continue
  h=H[0]+abs(H[a])+abs(H[b])+abs(H[a^b])
  if h<N:continue
  for A,B in product((1,-1),repeat=2):
   if H[0]+A*H[a]+B*H[b]+A*B*H[a^b]==N: Z.append((int(a),int(b),int(A<0),int(B<0)))
 gens=[]
 for t in range(1,N):
  # Mask vanishing on D
  D=(r^r[t^x]); z=wh(D); assert z[0]>0
  for a in np.flatnonzero(abs(z)==z[0])[1:]:gens.append((t,int(a)))
 return d,M,Z,gens,r
Tdim=[Tv(i)[0] for i in range(5)]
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
nc=[max(coverage(i).sum(0)) for i in range(5)]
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
Y=[cuts(i) for i in range(5)]
@cache
def budget(f):
 hs=np.cumsum([16*x for x,n in f for i in range(n)]+[0]*2048)
 d=np.arange(268,700,2)
 v=hs[1023+d//2]*4//128-128-4*d
 ok=v>=144
 assert ok.any() and not ok[-1] and np.all(np.diff(v)<=0)
 return (4*(d[ok]-267))//3,v[ok]
def test(i,args):
 f,t,k,g,v=args;n=len(t)
 X=np.zeros((n,65),np.int32)
 uz=np.array([*v,0,0,0,0,0],np.int32)
 rt=np.array(t,np.int32)
 lib.forms(n,k,Tdim[i],ct.c_uint64(g),ct.c_void_p(Y[i].ctypes.data),ct.c_void_p(uz.ctypes.data),ct.c_void_p(rt.ctypes.data),ct.c_void_p(X.ctypes.data))
 b,c=budget(f)
 if (2*k+len(v))<11-Tdim[i] and f==((4,1024),):
  # 30b+9 c_eff<=6728; iterate over b on multiples of two
  b=np.arange(0,247,2);c=np.minimum(852-3*b,(6728-30*b)//9)
  b,c=b[c>=144],c[c>=144]
 l=np.minimum.accumulate(X,axis=1)
 m=np.array([2*np.searchsorted(-z,-c)for z in l])
 m[m>=130]=999
 a=np.maximum(np.max(m,0),(np.sum(m,0)+nc[i]-1)//nc[i])
 ok=b>=a
 return a[ok],b[ok],c[ok],m[:,ok],X

def run(i,name,gen,folder):
 d,M,Z,G,T=Tv(i)
 assert len(Z)==7 and nc[i]==4
 assert set(tuple(sorted((a,b,a^b))) for a,b,*_ in Z)=={tuple(sorted((2,j,2^j))) for j in (1,4,5,8,9,12,13)}
 vals=[d,len(M),*M,len(G),*sum(map(list,G),[]),len(Z),*sum(map(list,Z),[])]
 with (folder/(name+'.out')).open('w') as out:
  result=subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=out,stderr=subprocess.PIPE)
 total,expected=map(int,result.stderr.splitlines()[-1].split()[-2:])
 cnt=surv=mx=0
 for args in data(name):
  f,t,k,g,v=args
  cnt+=1
  a,b,c,m,X=test(i,args)
  if not len(a):continue
  surv+=1
  assert i<4 and 2 in v and f==((4,1024),)
  assert all(sorted(w) in ([3,3,3,3],[3,3,4,4]) for w in t)
  mx=max(mx,int(max(b)))
 assert cnt==expected and mx<=108
 assert (total,cnt,surv)==[(2187,1553,14),(5882,4571,20),(19293,15297,306),(28740,25990,33),(2995,2929,0)][i]
 print(name,total,cnt,surv,mx,flush=True)

if __name__=='__main__':
 gen,path,out=sys.argv[1:]
 lib=ct.CDLL(path)
 folder=Path(out)
 for i,name in enumerate('ABCDE'):
  run(i,name,gen,folder)
