"""Degree nine at 608, classes F and G. See nine608fg.md."""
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
models=[('ab cd','be af','0'),('ab cd','ef ag','0')]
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
Tdim=[Tv(i)[0] for i in range(2)]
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
nc=[max(coverage(i).sum(0)) for i in range(2)]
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
Y=[cuts(i) for i in range(2)]
@cache
def budget(f):
 hs=np.cumsum([16*x for x,n in f for i in range(n)]+[0]*2048)
 d=np.arange(268,700,2)
 v=hs[1023+d//2]*4//128-128-4*d
 ok=v>=144
 assert not ok[-1] and np.all(np.diff(v)<=0)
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

def make(i):
 d,_,_,_,T=Tv(i);t=np.arange(2048)
 TT=T[t%len(T)]
 G=[]
 for j in (1,2):
  pairs=([2,3,4,5] if j==1 else [3,6,2,7] if i==0 else [6,7,2,8])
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
  return (0 if t<=0 else ([0,80,80,72][i]-128//2**t if i!=3 or t>1 else 24))
 def pair(i,j):
  m,n=[h for h in range(4)if h not in [i,j]]
  return min(r[i]+r[j],r[m]+r[n])
 a=[i for i in [1,2,3] if i!=other]
 t=3
 c1=lo(other,1)+sum(lo(i,t-s-pair(i,0))for i in a)
 c2=sum(lo(i,t-min(s+pair(i,0),pair(i,other)))for i in a)
 return min(c1,c2)
def incidence_start(i,x):
 f,t,k,g,v=x;a,b,c,m,C=test(i,x)
 pol=bi.pols(word(i,k,g,v))
 h=np.sum(9**sj.ranks(pol),axis=1)
 assert np.all((144<=c)&(c<3*384))
 z=np.searchsorted(bi.C,c//3,side='right')-1
 S1,S2=bi.bs(h[:60])[z],bi.bs(h[60:])[z]
 hi=bi.bfloor(h)[z]
 ok=(b>=hi)&(S1+S2<=30*b)&(np.maximum(S1,S2)<=24*b-9*a)
 return a[ok],b[ok],c[ok],z[ok],h

def stationary():
 for l in [1,2,3]:
  for ze in [0,1]:
   low=1000
   for s in range(5):
    for r in product(range(5),repeat=4):
     if sum(r)<(3 if l==3 else 2):continue
     d=sum(max(R[t],48 if ze else 32)for t in r)
     if ze:
      if 0 not in r:continue
      d-=48
     low=min(low,max(32,R[s])+cb(r,s,l)+d)
   print('stationary lower bound',l,ze,low)
   assert low>284

edges=list(combinations(range(4),2))
@cache
def finish(t,l,ranks,A):
 best=256
 for d in product([32,48,56,60,64],repeat=4):
  if sum(d)>=best:continue
  if any(min(A,w)==32 and max(A,w)<64 or A<64 and h==4 and w<64
         or w==48 and (A in [48,60] or A==56 and l==2)
         for w,h in zip(d,t)):continue
  for (i,j),(a,b)in zip(edges,ranks):
   r,s=sorted((d[i],d[j]))
   if r==32 and (s==32 or s<min(64,2*(1+a+b))):break
   if r==32 and l==2 and (s==48 or a>=8 and s<64):break
   if r==s==48 and (a==9 or a==8 and (l==2 or A==56)):break
  else:best=sum(d)
 return best

def incidence(a,b,e,z,h):
 # Four parallel sections at label zero go with the same seven-flat.
 y=np.array([bi.floorI(int(r))[z] for r in h]).reshape(2,15,4,len(z)).sum(2)
 caps={}
 for A in (0,32,48,56,60,*range(64,int(max(b))+1,2)):
  if A>max(b):break
  lo=np.maximum(0,(y-A+3)//4)
  D=np.maximum(lo.max(1),(lo.sum(1)+5)//6).sum(0)
  ok=(a<=A)&(A+D<=b)
  if ok.any():caps[A]=max(e[ok])//3
 return caps

def run(i,name,gen,folder):
 d,M,Z,G,T=Tv(i)
 assert Z==[(1,2,0,0)] and nc[i]==1
 beta(i)
 X=make(i)
 assert X.shape==(120,2048)
 for j in (1,2):
  A=X[60*(j-1):60*j]
  assert np.all(A[:,::4].sum(0)==15)
  assert np.all(A[:,j::4].sum(0)==24*(1-T[j::4][np.arange(512)%(len(T)//4)]))
  assert np.all(A.reshape(15,4,2048)[:,:,::4].sum(1)==1)
 vals=[d,len(M),*M,len(G),*sum(map(list,G),[]),len(Z),*sum(map(list,Z),[])]
 with (folder/(name+'.out')).open('w') as out:
  result=subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=out,stderr=subprocess.PIPE)
 total,expected=map(int,result.stderr.splitlines()[-1].split()[-2:])
 cnt=surv=inc=single=0
 for x in data(name):
  cnt+=1
  f,t,k,g,v=x
  if not len(test(i,x)[0]):continue
  surv+=1
  a,b,e,z,h=incidence_start(i,x)
  if len(b)==0:continue
  caps=incidence(a,b,e,z,h)
  if not caps:continue
  inc+=1
  slopes=set(sj.span(v))&{1,2,3}
  assert len(slopes) in (1,3) and f==((4,1024),), (name,cnt,x,caps)
  l=1+(len(slopes)==3)
  single+=l==1
  assert len(t)==1 and min(t[0])>=3
  pol=bi.pol9(word(i,k,g,v))
  gamma=list(map(sq,pol))
  ranks=tuple((bi.rk(a^b,1),bi.rk(a^b,2)) for a,b in combinations(gamma,2))
  assert min(a for a,b in ranks)>=7
  for A,cap in caps.items():
   if A==0:continue
   floor=finish(t[0],l,ranks,min(A,64))
   assert floor>min(cap,268-A),(name,cnt,x,ranks,A,cap,floor)
 print(name,total,cnt,surv,inc,single,inc-single,'none left',flush=True)
 assert cnt==expected
 assert (total,cnt,surv,inc,single)==[(54224,40933,1018,456,168),(50567,42282,1286,328,106)][i]

if __name__=='__main__':
 gen,path,out=sys.argv[1:]
 lib=ct.CDLL(path)
 folder=Path(out)
 stationary()
 for i,name in enumerate('FG'):
  run(i,name,gen,folder)
