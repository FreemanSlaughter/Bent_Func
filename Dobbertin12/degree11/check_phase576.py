"""Spectral records and section costs for classes A to I. See phase576.md."""
from functools import cache
import ctypes as ct
import sys, subprocess
from pathlib import Path
import numpy as np
from itertools import combinations,product
from check_planes448 import wh
from check_r10pairs import rank,sq,mul
models=[('ab','cd','1'),('ab','ab cd','e'),('ab','ac bd','e'),('ab','ac de','f'),('ab','cd ef','g'),('ab cd','ab bc ad','0'),('ab cd','bc ae','0'),('ab cd','ce af','0'),('ab cd','ab ef','0')]
def bits(n):return [1<<i for i in range(n.bit_length())if n>>i&1]
@cache
def Tv(i):
 a,b,c=models[i];d=ord(max(a+b+c))-94
 assert 6<=d<=9
 v={s:(1<<(k+2)) for k,s in enumerate('abcdefg')}
 v.update({'1':0})
 M=[sum(v[h]for h in w)+2**t for t,h in enumerate((a,b))for w in h.split()]
 if c!='0':M.append(3|v[c])
 N=1<<d
 x=np.arange(N)
 r=sum(((x&m)==m).astype(int) for m in M)%2
 H=wh(1-2*r)
 assert H[0]*2048//N==896
 from collections import Counter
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
Tdim=[Tv(i)[0] for i in range(9)]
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
nc=[max(coverage(i).sum(0)) for i in range(9)]
assert list(nc)==[7,4,4,4,4,6,2,2,1]
assert np.count_nonzero(coverage(5).sum(0)>2)==1
assert all(1 in (a,b,a^b) for a,b,*_ in Tv(0)[2][1:7])
assert all(2 in (a,b,a^b) for a,b,*_ in Tv(0)[2][7:])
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
Y=[cuts(i) for i in range(9)]
@cache
def budget(f):
 hs=np.cumsum([16*x for x,n in f for i in range(n)]+[0]*2048)
 d=np.arange(254,700,2)
 v=hs[1023+d//2]*4//128-128-4*d
 ok=v>=144
 assert ok.any() and not ok[-1] and np.all(np.diff(v)<=0)
 return (4*(d[ok]-253))//3,v[ok]
def test(i,args):
 f,t,k,g,v=args;n=len(t)
 X=np.zeros((n,65),np.int32)
 uz=np.array([*v,0,0,0,0,0],np.int32)
 rt=np.array(t,np.int32)
 lib.forms(n,k,Tdim[i],ct.c_uint64(g),ct.c_void_p(Y[i].ctypes.data),ct.c_void_p(uz.ctypes.data),ct.c_void_p(rt.ctypes.data),ct.c_void_p(X.ctypes.data))
 b,c=budget(f)
 if (2*k+len(v))<11-Tdim[i] and f==((4,1024),):
  # 30b+9 c_eff<=7288; iterate over b on multiples of two
  b=np.arange(0,247,2);c=np.minimum(908-3*b,(7288-30*b)//9)
  b,c=b[c>=144],c[c>=144]
 l=np.minimum.accumulate(X,axis=1)
 m=np.array([2*np.searchsorted(-z,-c)for z in l])
 m[m>=130]=999
 a=np.maximum(np.max(m,0),(np.sum(m,0)+nc[i]-1)//nc[i])
 ok=b>=a
 return a[ok],b[ok],c[ok],m[:,ok],X
def pols(i,args,j):
 d=Tdim[i];f,t,k,g,v=args
 X=Y[i][j*45:][:45]
 Q=np.zeros((11,11),dtype=int)
 for x in range(d):
  for y in range(x):Q[x,y]=g&1;g>>=1
 for l in range(k):Q[d+2*l,d+2*l+1]=1
 for l,w in enumerate(v):
  for x in range(d):Q[d+2*k+l,x]=(w>>x)&1
 Q=Q^Q.T
 A=X[:9,None]>>np.arange(11)&1
 R=A@Q@A.T%2
 q=[{(1<<a)|(1<<b)for a,b in combinations(range(9),2)if R[a,b]^(h[a]>>b&1)}for h in X[9:].reshape(4,9)]
 return q
def rk(h):
 return [rank([sum(1<<(y|z)for z in h if not z&y)for y in w])for w in [bits(511),[a|b for a,b in combinations(bits(511),2)]]]

def structural():
 for i in range(5):
  d,M,Z,_,_=Tv(i)
  if i:assert rank([sum(1<<(m^h) for m in M if m&h) for h in bits((1<<d)-1)])==d
  for j,(a,b,u,v) in enumerate(Z):
   P=Y[i][45*j+9:45*(j+1)].reshape(4,9)
   assert not P[0].any() and len(set(map(tuple,P)))==4 and not np.bitwise_xor.reduce(P).any()
   assert (2 in (a,b,a^b) or not i and 1 in (a,b,a^b))
 # Opposite differences for the exceptional C normal form.
 args=(None,None,0,16384,(1,2,4,8))
 for j,(a,b,*_) in enumerate(Tv(2)[2]):
  G=list(map(sq,pols(2,args,j)))
  sel=1 if a==2 else 2
  assert (a if sel==1 else b)==2
  z=set(1<<k for k,y in enumerate(Y[2][45*j:45*j+9]) if y&1)
  for u,w in combinations(range(4),2):
   if (u^w)&sel:
    F=G[u]^G[w]
    if j:assert rk(F)==[8,19] and z and not mul(F,z)
    else:assert rk(F)==[7,16] and not z

def refine(i,args,a,b,c,m):
 f,t,k,g,v=args
 V={0}
 for z in v: V |= {u^z for u in V}
 assert f==((4,1024),) and 2 in V
 if i==0:assert 1 in V
 assert all(sorted(h)in ([3]*4,[3,3,4,4],[4]*4)for h in t)
 low=np.where((c>=576)&np.array([sum(h)==12 for h in t])[:,None],56,64)
 M=np.maximum(m,low)
 if i:
  lo=(M.sum(0)+3)//4
 else:
  u=M[1:7].sum(0);w=M[7:].sum(0)
  lo=(3*np.maximum(u,w)+np.minimum(u,w)+11)//12
 if 2*k+len(v)<11-Tdim[i] or not np.any(lo<=b):return 0
 assert i
 if i==2 and k==0 and v==(1,2,4,8) and g and not g&~(16384|524288|1048576):return 2
 good=[]
 for j,(a0,b0,*_) in enumerate(Tv(i)[2]):
  sel=1 if a0==2 else 2 if b0==2 else 3
  assert (a0 if sel&1 else 0)^(b0 if sel&2 else 0)==2
  G=list(map(sq,pols(i,args,j)))
  good.append(all(x==9 and (y>=22 or y==20 and sum(t[j])==16) for u,w in combinations(range(4),2) for x,y in [rk(G[u]^G[w])] if ((u^w)&sel).bit_count()%2))
 assert sum(good)>=4,(i,args)
 assert max(b[lo<=b])<=142
 return 1

def run(i,name,gen,folder):
 d,M,Z,G,T=Tv(i)
 if gen:
  vals=[d,len(M),*M,len(G),*sum(map(list,G),[]),len(Z),*sum(map(list,Z),[])]
  with (folder/(name+'.out')).open('w') as out:
   subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=out)
 with (folder/(name+'.short')).open('w')as dst:
  cnt=[0]*6
  for args in data(name):
   f,t,k,g,v=args
   cnt[0]+=1
   a,b,c,m,X=test(i,args)
   if not len(a):continue
   cnt[1]+=1
   if i==5:a=np.maximum(a,(m.sum(0)-128+1)//2)
   if i==0:
    u=m[1:7].sum(0);w=m[7:].sum(0)
    a=np.maximum(a,(3*np.maximum(u,w)+np.minimum(u,w)+11)//12)
   ok=b>=a
   if not ok.any():continue
   cnt[2]+=1
   assert i!=5
   print(k,g,*v,file=dst)
   if i<5:
    r=refine(i,args,a[ok],b[ok],c[ok],m[:,ok])
    cnt[3+r]+=1
  print(name,*cnt,flush=True)
if __name__=='__main__':
 structural()
 gen,path,out=sys.argv[1:]
 lib=ct.CDLL(path)
 folder=Path(out)
 for i,name in enumerate('ABCDEFGHI'):
  run(i,name,gen,folder)
