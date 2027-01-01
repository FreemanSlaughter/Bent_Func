"""Phase checks for U0–U13, U5b, U11b and U12b at weight 640."""
import numpy as np
from check_planes448 import wh
from check_pencil640 import models as allmodels
from check_nine576i import hr
from check_r10pairs import sq
import check_nine576j as sj
import check_nine576i as bi
from collections import Counter
from itertools import combinations,product
from functools import cache
from check_r10pairs import rank
from pathlib import Path
import sys,subprocess
import ctypes as ct
models={i:m for i,m in allmodels.items() if int(i.rstrip("b"))<14}
@cache
def Tv(i):
 d,M=models[i]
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
nc={i:max(coverage(i).sum(0)) for i in models}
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
 if 2*k+len(v)+Tdim[i]<11 and f==((4,1024),):
  b=np.arange(0,246,2);c=np.minimum(796-3*b,(6168-30*b)//9)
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
 for j in (1,2):
  pairs=[0,1,2,3]
  for bm,_ in sj.spaces(2,16):
   p=bi.pol9(TT)[j]
   span0=sorted(set(sj.span([sum(x^(1<<l)for x in p if x&(1<<l))for l in range(9)])))
   assert len(span0)==16
   v=[]
   for z in span0:
    if z not in sj.span(v):v.append(z)
   b,c=[int(np.bitwise_xor.reduce([x*4 for k,x in enumerate(v)if m>>k&1]))for m in bm]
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
R=[0,64,96,112,120]
def incidence_start(i,x):
 f,t,k,g,v=x;a,b,c,m,C=test(i,x)
 a=m[0]
 ok=c>=144;a,b,c=a[ok],b[ok],c[ok]
 pol=bi.pols(word(i,k,g,v))
 h=np.sum(9**sj.ranks(pol),axis=1)
 assert np.all((144<=c)&(c<3*384))
 z=np.searchsorted(bi.C,c//3,side='right')-1
 S1,S2=bi.bs(h[:60])[z],bi.bs(h[60:])[z]
 hi=bi.bfloor(h)[z]
 ok=(b>=hi)&(S1+S2<=30*b)&(np.maximum(S1,S2)<=24*b-9*a)
 return a[ok],b[ok],c[ok],z[ok],h

def general(i,args):
 f,t,k,z,v=args
 a,b,e,y,h=incidence_start(i,args)
 if not len(a):return
 Q=word(i,k,z,v)
 P=bi.pol9(Q)
 G=list(map(sq,P))
 D=tuple((bi.rk(G[i]^G[j],1),bi.rk(G[i]^G[j],2))for i,j in combinations(range(4),2))
 W=tuple(l for l in [1,2,3] if l in sj.span(v))
 X=test(i,args)[4][0]
 ab=set()
 hist=(np.array([bi.floorI(int(r))[y] for r in h]).reshape(2,15,4,len(y)).sum(2))
 for A in (0,32,48,56,60,*range(64,int(max(b))+1,2)):
  if A>max(b):break
  lo=np.maximum(0,(hist-A+3)//4)
  F=np.maximum(lo.max(1),(lo.sum(1)+5)//6).sum(0)
  ok=(a<=A)&(A+F<=b)
  ok&=e>=X[min(124,A)//2]
  if ok.any():ab.add((A,int(max(e[ok])),int(max(b[ok]-A))))
 return W,D,ab
def cb(r,s,l,t,w):
 other=next(i for i in [1,2,3] if (i&l).bit_count()!=1)
 def lo(i,t):
  if t<=0:return 0
  return [0,80,80,64][i]-64//(1<<t)-64//(1<<(max(t,w-t)if i==3 else t))
 def pair(i,j):
  m,n=[h for h in range(4)if h not in [i,j]]
  return min(r[i]+r[j],r[m]+r[n])
 a=[i for i in [1,2,3] if i!=other]
 c1=lo(other,1)+sum(lo(i,t-s-pair(i,0))for i in a)
 c2=sum(lo(i,t-min(s+pair(i,0),pair(i,other)))for i in a)
 return min(c1,c2)
@cache
def stat(t,w,l):
 low=9999
 for ze in (0,1):
  for s in range(5):
   for r in product(range(5),repeat=4):
    if sum(r)<(w if l==3 else 2):continue
    if ze and 0 not in r:continue
    d=sum(max(R[x],48 if ze else 32)for x in r)-(48+16*(w==1))*ze
    a=max(32 if not ze else 64,R[s])
    if ze and t==3 and s:a=max(88,a)
    beta=cb(r,s,l,t,w)
    cost=3*(a+beta+d)+(80 if t==4 else 32)*ze
    low=min(low,cost)
 return low
@cache
def check_nonstationary(t,w,n,D,A):
 if A<=32:return 9999
 if t==4:
  return 128+3*168
 # t==3
 allow=(56,60,64) if A==48 or A==60 else (48,56,60,64) if A==56 else (32,48,56,60,64)
 best=1000
 for vals in product(allow,repeat=4):
  if sum(vals)>=best:continue
  ok=True
  for (x,y),(a,b)in zip(combinations(vals,2),D):
   x,y=min(x,y),max(x,y)
   if x==32:
    if y==32 and a>=6 or y<min(64,2*(1+a+b)):ok=False;break
   if x==32 and n>=2 and a>=7 and y<56:ok=False;break
   if x==32 and n>=2 and a>=8 and y<64:ok=False;break
   if x==48 and y==48 and a>=9-(n>=2):ok=False;break
   if A==56 and 48 in [x,y] and (n>=2 or (x==y and a==8)):ok=False;break
  if ok:best=sum(vals)
 return 3*best
@cache
def beta_floor(i):
 d,M,Z,G,T=Tv(i)
 assert d<11
 y=np.arange(256)
 def val(S):
  r=[]
  for m in range(256):
   if m.bit_count()>3:continue
   a=sum(int.from_bytes(np.packbits(((y&m)==m)&(T[(4*y+j)%len(T)]==0)).tobytes(),"little")<<(256*j)for j in S)
   if m.bit_count()==3:r.append(a)
   else:
    for j in S:r.append(a&(((1<<256)-1)<<(256*j)))
  return rank(r)-sum(rank([int.from_bytes(np.packbits(((y&m)==m)&(T[(4*y+j)%len(T)]==0)).tobytes(),"little")for m in range(256)if m.bit_count()<3])for j in S)

 if all(val(S)==56 for S in combinations(range(1,4),2)):return 16
 return 8 if val((1,2,3))==56 else 0

def need_more(i,args,W,D,ab,w):
 f,t,k,z,v=args
 assert f==((4,1024),)
 if not W or i=='12b':return True
 m=t[0][0]
 assert m in (3,4) and t[0]==(m,)*4
 assert all(a>=7 or (a==5 and w==1 and j^l==3)
           for (a,b),(j,l) in zip(D,combinations(range(4),2)))
 assert m!=4 or min(a for a,b in D)>=7
 for slope in W:assert stat(m,w,slope)>796
 beta=beta_floor(i)
 for A,e,b in ab:
  u=check_nonstationary(m,w,len(W),D,min(A,64))
  if min(e,796-3*(A+beta))>=u:return True
 return False

def run(i,gen,folder):
 d,M,Z,G,T=Tv(i)
 assert Z[0]==(1,2,0,0)
 X=make(i)
 assert X.shape==(120,2048)
 for j in (1,2):
  A=X[60*(j-1):60*j]
  assert np.all(A[:,::4].sum(0)==15)
  assert np.all(A[:,j::4].sum(0)==24*(1-T[j::4][np.arange(512)%(len(T)//4)]))
  assert np.all(A.reshape(15,4,2048)[:,:,::4].sum(1)==1)
 w=hr(bi.pol9(word(i,0,0,()))[3])
 vals=[d,len(M),*M,len(G),*sum(map(list,G),[]),len(Z),*sum(map(list,Z),[])]
 with (folder/(i+'.out')).open('w') as out:
  result=subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=out,stderr=subprocess.PIPE)
 total,expected=map(int,result.stderr.splitlines()[-1].split()[-2:])
 cnt=passed=surv=inc=h=0
 with (folder/(i+'.hard')).open('w') as out:
  for args in data(i):
   f,t,k,g,v=args
   cnt+=1
   if not len(budget(f)[0]):continue
   passed+=1
   if not len(test(i,args)[0]):continue
   surv+=1
   res=general(i,args)
   if not res or not res[2]:continue
   inc+=1
   if not need_more(i,args,*res,w):continue
   h+=1
   print((*args,0,0),file=out)
 assert cnt==expected
 print('U'+i,total,cnt,passed,surv,inc,h,flush=True)

if __name__=='__main__':
 gen,hgen,path,out=sys.argv[1:5]
 folder=Path(out)
 lib=ct.CDLL(path)
 for i in (list(models) if len(sys.argv)==5 else sys.argv[5:]):
  run(i,hgen if i in ('0','2') else gen,folder)
