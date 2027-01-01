"""Degree nine at 640, U15 through U19b. See nine640high.md."""
import check_nine576j as sj
import check_nine576i as bi
from functools import cache
import ctypes as ct
import sys, subprocess
from pathlib import Path
import numpy as np
from itertools import combinations,product
from check_planes448 import wh
from check_r10pairs import rank,sq
models=[('ab cd',q,'0') for q in ['ab eh fg','ah cg ef','ag bf ce','ag bc ef','af bd ce','ab ad bc ef']]
@cache
def Tv(i):
 a,b,c=models[i];d=ord(max(a+b+c))-94
 assert d<=10
 v={s:(1<<(k+2)) for k,s in enumerate('abcdefgh')}
 v.update({'1':0})
 M=[sum(v[h]for h in w)+2**t for t,h in enumerate((a,b))for w in h.split()]
 if c!='0':M.append(3|v[c])
 N=1<<d
 x=np.arange(N)
 r=sum(((x&m)==m).astype(int) for m in M)%2
 H=wh(1-2*r)
 assert H[0]*2048//N==768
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
Tdim=[Tv(i)[0] for i in range(6)]
def coverage(i):
 d,M,Z,G,r=Tv(i);x=np.arange(1<<d)
 R=np.array([((np.bitwise_count(x&a)%2)==u)&((np.bitwise_count(x&b)%2)==v) for a,b,u,v in Z],int)
 return R
nc=[max(coverage(i).sum(0)) for i in range(6)]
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
Y=[cuts(i) for i in range(6)]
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
 if (2*k+len(v))<11-Tdim[i] and f==((4,1024),):
  # 30b+9 c_eff<=6168; iterate over b on multiples of two
  b=np.arange(0,247,2);c=np.minimum(796-3*b,(6168-30*b)//9)
  b,c=b[c>=144],c[c>=144]
 l=np.minimum.accumulate(X,axis=1)
 m=np.array([2*np.searchsorted(-z,-c)for z in l])
 m[m>=130]=999
 a=np.maximum(np.max(m,0),(np.sum(m,0)+nc[i]-1)//nc[i])
 ok=b>=a
 return a[ok],b[ok],c[ok],m[:,ok],X



def make(i):
 d,_,_,_,T=Tv(i);t=np.arange(2048)
 TT=T[t%len(T)]
 G=[]
 for j in (1,):
  pairs=[2,3,4,5]
  for bm,_ in sj.spaces(2,16):
   b,c=[sum(1<<pairs[k]for k in range(4)if k0>>k&1) for k0 in bm]
   lab=(np.bitwise_count(t&b).astype(int)&1)+2*(np.bitwise_count(t&c).astype(int)&1)
   zero=[r for r in range(4)if not TT[(lab==r)&(t%4==j)].any()]
   if not zero:continue
   assert len(zero)==1
   for l in range(4):
    m=lab^l^(((t&j)>0)*(l^zero[0]))^(((t&(3-j))>0)*4)
    U=[];v=int(np.argmax(m==0))
    for k in np.flatnonzero(m==0)^v:
     if int(k) not in sj.span(U):U.append(int(k))
    assert len(U)==8 and not any(TT[m==0])
    G.append((U,[int(np.argmax(m==h))for h in range(8)],m==0))
 U=np.array([a for a,b,c in G]);D=np.array([b for a,b,c in G]);X=np.array([c for a,b,c in G],int)
 bi.Z0=D[:,:,None];bi.Z1=U[:,None,:]^bi.Z0;bi.Z2=(U[:,None,bi.I]^U[:,None,bi.J])^bi.Z0
 return X
def word(i,k,g,v):
 d,M,Z,G,T=Tv(i);t=np.arange(2048);q=T[t%(1<<d)].copy()
 for a in range(d):
  for j in range(a):
   if g&1:q^=t>>a&t>>j&1
   g>>=1
 for j in range(k):q^=t>>(d+2*j)&t>>(d+2*j+1)&1
 for j,u in enumerate(v):q^=np.bitwise_count(t&u).astype(int)&(t>>(d+2*k+j))&1
 return q
def beta(i):
 x=Tv(i)[4][np.arange(1024)%(1<<Tdim[i])]
 L=[m for m in range(256)if m.bit_count()<=2]
 H=[m for m in range(256)if m.bit_count()==3]
 for a,b in combinations([1,2,3],2):
  U=[int(z)for z in np.flatnonzero(x[a::4]==0)]
  V=[int(z)for z in np.flatnonzero(x[b::4]==0)]
  rows=[sum(1<<j for j,m in enumerate(H)if m&z==m)|(sum(1<<j for j,m in enumerate(L)if m&z==m)<< (56+37*h))for h,S in enumerate([U,V])for z in S]
  assert (rank(rows),rank([r>>56 for r in rows]))==(128,72)
R=[0,64,96,112,120]
def cb(r,s,l):
 other=next(i for i in [1,2,3] if (i&l).bit_count()!=1)
 def lo(i,t):
  return (0 if t<=0 else ([0,80,72,72][i]-128//2**t if i==1 or t>1 else 24))
 def pair(i,j):
  m,n=[h for h in range(4)if h not in [i,j]]
  return min(r[i]+r[j],r[m]+r[n])
 a=[i for i in [1,2,3] if i!=other]
 t=3
 c1=lo(other,1)+sum(lo(i,t-s-pair(i,0))for i in a)
 c2=sum(lo(i,t-min(s+pair(i,0),pair(i,other)))for i in a)
 return min(c1,c2)
def stationary():
 for l in [1,2,3]:
  for ze in [0,1]:
   low=1000
   for s in range(5):
    for r in product(range(5),repeat=4):
     if sum(r)<(3 if l!=2 else 2):continue
     d=sum(max(R[t],48 if ze else 32)for t in r)
     if ze:
      if 0 not in r:continue
      d-=48
     low=min(low,max(32,R[s])+cb(r,s,l)+d)
   print('stationary lower bound',l,ze,low)
   assert low>284

def residual(i,args_list):
 X=make(i);d,M,Z,G,T=Tv(i)
 n0=n1=0
 assert X.shape==(60,2048) and np.all(X[:,::4].sum(0)==15)
 assert np.all(X[:,1::4].sum(0)==24*(1-T[1::4][np.arange(512)%(len(T)//4)]))
 assert np.all(X.reshape(15,4,2048)[:,:,::4].sum(1)==1)
 for args in args_list:
  f,t,k,g,v=args;a,b,e,m,X=test(i,args)
  pol=bi.pols(word(i,k,g,v))
  h=np.sum(9**sj.ranks(pol),axis=1)
  assert np.all((e>=144)&(e<3*384))
  z=np.searchsorted(bi.C,e//3,side='right')-1
  S=bi.bs(h)[z]
  hi=bi.bfloor(h)[z]
  ok=(b>=hi)&(S<=24*b-9*a)
  a,b,e,z=a[ok],b[ok],e[ok],z[ok]
  if not len(b):continue
  y=np.array([bi.floorI(int(r))[z] for r in h]).reshape(15,4,len(z)).sum(1)
  q=word(i,k,g,v)
  G=list(map(sq,bi.pol9(q)))
  values={}
  for A in [0,32,48,56,60,*range(64,int(max(b))+1,2)]:
   if A>max(b):break
   lo=np.maximum(0,(y-A+3)//4)
   D=np.maximum(lo.max(0),(lo.sum(0)+5)//6)
   ok=(a<=A)&(A+D<=b)
   if A<=124:ok&=e>=X[0,A//2]
   if A==0 and min(t[0])>=3:ok&=b>=16
   if ok.any():values[A]=(int(min(D[ok])),int(max(e[ok]))//3,int(max(b[ok]))-A)
  if not values:continue
  assert f==((4,1024),) and t==((3,3,3,3),)
  if max(z[1]for z in values.values())<=148:
   assert i==2
   smallcase(G)
   n0+=1
  else:
   assert i in (1,2)
   largecase(i,bi.pol9(q),G)
   n1+=1
 return n0,n1

def basis(p):
 return [sum(x^1<<i for x in p if x>>i&1)for i in range(9)]
def span(p):
 return set(sj.span(indep(p)))
def indep(p):
 B=[]
 for x in p:
  if rank(B+[x])>len(B):B.append(x)
 return B

def basis0(f):
 return indep([sum(1<<(x^1<<i) for x in f if x>>i&1)for i in range(9)])
def volume(b):
 return frozenset(k for k in range(512) if k.bit_count()==len(b) and rank([k&x for x in b])==len(b))
def ext(a,b):
 v=set()
 for x in a:
  for y in b:
   if not x&y:v.symmetric_difference_update([x|y])
 return v

def integer(h):return sum(1<<x for x in h)
def toset(v):return {i for i in range(512)if v>>i&1}
def ks(Z,a,b):
 p={};H=[0]
 def red(x,t):
  while x:
   j=x.bit_length()
   if j not in p:break
   f,g=p[j];x^=f;t^=g
  return x,t
 for s in (a,b):
  for k in range(512):
   if k.bit_count()!=2:continue
   v=integer(ext(Z[s],{k}))
   x,t=red(v,v if s==a else 0)
   if x:p[x.bit_length()]=x,t
   elif t and t not in H:H.extend([w^t for w in H])
 x,t=red(integer(sq(Z[a])^sq(Z[b])),integer(sq(Z[a])))
 return [] if x else [toset(t^h)for h in H]


def factor_tests(D):
 G=[]
 for y in range(1,512):
  j=y&-y;t={x for x in D if not x&j}
  for z in D:
   if z&j:
    t.symmetric_difference_update([z^j^1<<i for i in range(9) if y>>i&1 and not z>>i&1])
  if rank([sum(1<<(x^1<<j)for x in t if x>>j&1)for j in range(9)])<=4:G.append(y)
 return G
edges=list(combinations(range(4),2))
def smallcase(G):
 for a,b in edges:
  f=G[a]^G[b]
  assert bi.rk(f,1)>=8
  if a^b==1:continue
  for h in range(1,512):
   t=set()
   for j in range(9):
    if h>>j&1:t.symmetric_difference_update({x^1<<j for x in f if x>>j&1})
   assert not t or len(basis0(t))>3

@cache
def twozero(i):
 Z=bi.pol9(word(i,0,0,()))
 T=word(i,0,0,())
 for a in range(1,4):
  points=[x for x in range(512)if not T[4*x+a]]
  Y=[sum(1<<x for x in points if x&z==z) for z in range(512)if z.bit_count()<=3]
  Y4=[sum(1<<x for x in points if x&z==z) for z in range(512)if z.bit_count()==4]
  image=[integer(ext(Z[a],{z})) for z in range(512)if z.bit_count()==2]
  assert rank(image)==126-rank(Y+Y4)+rank(Y)
 K=[V for a,b in combinations(range(1,4),2)for V in ks(Z,a,b)]
 assert len(K)==[0,32,1024][i]
 return K

def gram(G,K):
 data=np.array([x for v in [*G,*K]for x in (len(v),*v)],np.int32)
 return lib.jointfloor(len(K),ct.c_void_p(data.ctypes.data))

def largecase(i,P,G):
 # Any two inactive corrections vanishing leave a tiny linear system.
 assert gram(G,twozero(i))>265
 W=[span(basis(p))for p in P]
 assert all(len(x)==64 for x in W)
 for a,b in edges:
  assert W[a]!=W[b]
  assert bi.rk(G[a]^G[b],1)>=8
  if a^b==1:continue
  assert len(W[a]&W[b])==16
  D=G[a]^G[b]
  assert len(basis0(D))==8 and bi.rk(D,1)==9 and bi.rk(D,2)==28
  assert len(factor_tests(D))<=1
 for U in combinations(W,3):
  S=indep(set.intersection(*U))
  assert len(S)<=4
  if len(S)==4:
   V=volume(S)
   assert gram(G,[V])>249

def coupled(i,k,g,v):
 G=list(map(sq,bi.pol9(word(i,k,g,v))))
 for a,b in edges:
  f=G[a]^G[b]
  r=bi.rk(f,1)
  assert r>=7
  if a^b!=1:
   assert r>=8 and 1+r+bi.rk(f,2)>=28

def final(i,lines):
 others=[];n=0
 for l in lines:
  n+=1
  a,b,c=l.rstrip().split(':')
  k,g,*v=map(int,a.split())
  f=tuple(tuple(map(int,w.split('.')))for w in b.split())
  t=tuple(map(int,c.split()[0]))
  if set(sj.span(v))&{1,2,3} and min(t)>=3 and f==((4,1024),):
   coupled(i,k,g,v)
  else:others.append((f,(t,),k,g,tuple(v)))
 beta(i)
 x,y=residual(i,others)
 return n,n-len(others),x,y

def run(i):
 d,M,Z,G,T=Tv(i)
 assert Z==[(1,2,0,0)] and nc[i]==1
 assert [int(T[j::4].sum()*2048//len(T))for j in range(4)]==[0,192,224,224]
 p=folder/str(i)
 vals=[d,len(M),*M,len(G),*sum(map(list,G),[]),len(Z),*sum(map(list,Z),[])]
 raw=' '.join(map(str,vals))+'\n'
 p.with_suffix('.in').write_text(raw)
 with p.with_suffix('.rep').open('w')as out:
  r=subprocess.run([gen],input=raw,text=True,check=True,stdout=out,stderr=subprocess.PIPE)
 total,count=map(int,r.stderr.splitlines()[-1].split()[-2:])
 with p.with_suffix('.rep').open()as inp:
  f=subprocess.run([red,str(p.with_suffix('.in'))],stdin=inp,text=True,capture_output=True,check=True)
 assert int(f.stderr.split()[1])==count
 stats=final(i,f.stdout.splitlines())
 assert int(f.stderr.split()[3])==stats[0]
 return total,count,*stats

if __name__=='__main__':
 gen,red,path,dest=sys.argv[1:]
 folder=Path(dest)
 lib=ct.CDLL(path)
 stationary()
 expected=[(118088, 113587, 358, 348, 0, 0), (2147694, 2026318, 5103, 3774, 0, 38), (2803509, 2109826, 11275, 11048, 4, 60), (523872, 440012, 2610, 2586, 0, 0), (546575, 396950, 3297, 3297, 0, 0), (537414, 390598, 2056, 2056, 0, 0)]
 for i in range(6):
  row=run(i)
  print(i,row,flush=True)
  assert row==expected[i]
