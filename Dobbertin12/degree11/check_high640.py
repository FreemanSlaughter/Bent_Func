"""The equality case and four disjoint-triple classes at weight 640. See high640.md."""
import sys, os, subprocess, json
from pathlib import Path
from check_last624e import rad, counts, rows, nonzero
import check_triples640
certfile=Path(__file__).with_name('high640.json').resolve()
import numpy as np
from itertools import combinations,product,permutations
from functools import cache
from collections import Counter,defaultdict
from check_planes448 import wh
from check_r10pairs import rank
def span(b):
 s=[0]
 for x in b:s+= [x^a for a in s]
 return sorted(s)
def spaces(n,r,s=(0,),b=()):
 if not r:
  yield b
  return
 for x in range(b[-1]+1 if b else 1,1<<n):
  if all(x^z>x for z in s[1:]):yield from spaces(n,r-1,s+tuple(x^z for z in s),b+(x,))
gl=[np.array([0]+[(a if i&1 else 0)^(b if i&2 else 0)^(c if i&4 else 0)for i in range(1,8)]) for a,b,c in permutations(range(1,8),3)if a^b^c]
def polar():
 for mode in range(3):
  seen=set()
  for n in range([4,2,2][mode]+1):
   for rad in spaces(6,n):
    v=[x&7 for x in rad];w=[x>>3 for x in rad];r=rank(v),rank(w),rank([x^y for x,y in zip(v,w)])
    if mode==0:
     if not all(1<=t<=2 for t in r):continue
    elif mode==1:
     if r[:2]!=(1,1):continue
    if rad in seen:continue
    for g in gl:
     h=[int(g[x&7]+8*g[x>>3])for x in rad]
     b=[]
     for x in span(h):
      if x not in span(b):b.append(x)
     seen.add(tuple(b))
    used=set()
    for m in product(range(8), repeat=[0,2,3][mode]):
     if m in used:continue
     if mode==0: a=b=[]
     elif mode==1:
      a=[0,0];b=list(m)
      if not 1<=rank(b+[x^y for x,y in zip(v,w)])<=2:continue
     else:
      i,j,k=m
      a=[0,0,i];b=[0,j,k]
      if rank([i]+v)!=1 or rank([j]+w)!=1 or rank([i^j^k]+[x^y for x,y in zip(v,w)])!=1:continue
     for g in gl:
      if all(g[x]==x for x in v+w):used.add(tuple(int(g[x])for x in m))
     yield mode,a+v,b+w
def par(x):return np.bitwise_count(x).astype(int)%2
@cache
def aff(d):return par(np.arange(1<<d)[:,None]&np.arange(1<<d))
def m256(mode,a,b):
 n=len(a);d=n+3;N=1<<d;t=np.arange(N)
 x=t%8;y=t>>3
 z=(x==0).astype(int)
 f=z.copy();g=z.copy()
 if mode:
  f^=y&1&(y>>1)
  g^=y&1&(y>>mode)
 for i,(r,s) in enumerate(zip(a,b)):
  f^=par(x&r)&(y>>i)
  g^=par(x&s)&(y>>i)
 cols=[z,f,g,z^f^g]
 W=[wh(1-2*i) for i in cols]
 ix=[np.flatnonzero(abs(w)*4==N)for w in W]
 def shifts(i):
  return np.sign(W[i][ix[i]])[:,None]*W[i][ix[i][:,None]^t]
 def word(i,r):
  return cols[i]^aff(d)[ix[i][r]]^int(W[i][ix[i][r]]<0)
 if not all(len(s) for s in ix[1:]):return
 B,C,D=[shifts(i)[:,1:]for i in [1,2,3]]
 for l,m in product(range(len(B)),range(len(C))):
  good=(abs(B[l]+C[m])+abs(W[0][1:]+D)<=N//2)&(abs(B[l]-C[m])+abs(W[0][1:]-D)<=N//2)
  for k in np.flatnonzero(good.all(1)):
   yield np.concatenate([z,word(1,l),word(2,m),word(3,k)])
def stats(T):
 H=abs(wh(1-2*T)[1:])*2048//len(T)
 return tuple((int(x),int((H==x).sum()))for x in np.unique(H)if x)
def get():
 for m,a,b in polar():
  for T in m256(m,a,b):yield m,T
def norm(T):
 q=T.reshape(4,-1)
 s=np.arange(q.shape[1])
 return np.concatenate([min([a[s^i] for i in s[::8]],key=lambda l:l.tobytes()) for a in q])
def forms():
 seen=set()
 for m,T in get():
  a=norm(T);k=a.tobytes()
  if k in seen:continue
  seen.add(k)
  yield a
def sig(t):
 x=np.arange(len(t))
 W=wh(1-2*t)
 D=wh(W*W)//len(t)
 freq=abs(W)
 sig=Counter(zip(D,wh(freq),wh((W==0)*1),wh((freq==max(freq[1:]))*1)))
 return stats(t),tuple(sorted(sig.items()))
def anf(T):
 t=T.copy();x=np.arange(len(t))
 for i in range(len(t).bit_length()-1):
  y=x[x>>i&1>0];t[y]^=t[y^(1<<i)]
 return list(map(int,np.flatnonzero(t)))
def coloring(U):
 W=wh(1-2*U)
 c=np.abs(W)
 for k in range(2):
  for j in range(2):
   a=[wh((c==i).astype(int))for i in np.unique(c)]
   c=np.unique(np.stack(a).T,axis=0,return_inverse=True)[1].flatten()
 return W,c
class Search:
 def __init__(self,t):
  self.W,C=coloring(t)
  self.d=len(t).bit_length()-1
  self.N=len(t)
  u=np.array([0])
  self.b=[];self.secs=[]
  opts=np.flatnonzero(self.W)
  for j in range(self.d):
   opts=np.setdiff1d(opts,u)
   a=C[u^opts[:,None]]
   _,id0,n=np.unique(a,axis=0,return_inverse=True,return_counts=True)
   q=int(opts[n[id0].argmin()]);self.b.append(q)
   self.secs.append((int(C[q]),C[u^q],self.W[u^q]))
   u=np.r_[u,u^q]
  self.base=u
 def solve(self,t,auto=False):
  W,C=coloring(t)
  def children(j,m,s):
   c,b,w=self.secs[j]
   opts=np.flatnonzero(C==c)
   if not len(opts):return
   ni=m^opts[:,None];sign=(self.W[self.b[j]]*W[opts]<0)
   valid=(C[ni]==b)&(W[ni]==np.where(sign[:,None],-s,s)*w)
   for i in np.flatnonzero(np.all(valid,1)):
    yield np.r_[m,ni[i]],np.r_[s, -s if sign[i] else s]
  def extend(j,m,s):
   if j==self.d:
    T=m[np.argsort(self.base)];sg=s[np.argsort(self.base)]
    assert len(set(T))==self.N
    G=T[1<<np.arange(self.d)]
    assert np.all(T==np.bitwise_xor.reduce(G*(np.arange(self.N)[:,None]>>np.arange(self.d)&1),1))
    b=sum(1<<i for i in range(self.d)if sg[1<<i]<0)
    assert (self.W==W[T]*(1-2*par(b&np.arange(self.N)))).all()
    return tuple(map(int,G)),b
   for u,v in children(j,m,s):
    z=extend(j+1,u,v)
    if z is not None:return z
  if not auto:return extend(0,np.array([0]),np.array([1]))
  G=[];o=1
  for j in range(self.d):
   n=0
   for a,s in children(j,self.base[:1<<j],np.ones(1<<j,dtype=int)):
    z=extend(j+1,a,s)
    if z is not None:
     n+=1
     if a[1<<j]!=self.b[j]:G.append(z[0])
   assert n
   o*=n
  return G,o
def classify():
 S={}
 for t in forms():
  w=sig(t)
  for i,(U,H)in enumerate(S.get(w,[])):
   if H.solve(t):break
  else:
   S.setdefault(w,[]).append((t,Search(t)))
 return [a for v in S.values()for a in v]
def extra(i):
 k,s,b={6:(1,[1],[0,2,4,6]),9:(0,[1,2],[0,4]),10:(0,[1,10],[0,2,4,6]),11:(0,[9,18],[])}[i]
 x=np.arange(1<<(7+len(s)+2*k))
 T=((x%8==0)^(x//8%8==0)).astype(int)
 Q=sum([((x&j)==j).astype(int) for j in b], np.zeros_like(T))%2
 for j,h in enumerate(s):Q^=(x>>(7+j)&1)*par(x&h)
 Q^=k*(x>>8&x>>9&1)
 return T^(x>>6&1)*Q
def G(n):
 d,k,*u=map(int,open('gen'+str(n)+'.in').read().split())
 M=np.array(u[k+1:-1]).reshape(-1,d)
 return d,M

def flag(n):
 d,M=G(n)
 if d==10:return -1
 g=np.bitwise_or.reduce(M,axis=0)
 q=[k for k in range(1,1<<d) if k.bit_count()>=2 and all(not(int(a)&~k) for i,a in enumerate(g)if k>>i&1)]
 return min(q,key=lambda x:abs(x.bit_count()-(d-5))) if min(k.bit_count() for k in q)<=d-3 else 0
import ctypes as ct
import check_nine624e as E
import check_nine576j as sj
def prepare(n):
 d,r,*a=map(int,Path(f'gen{n}.in').read_text().split())
 X=np.arange(2048)
 T=sum(((X&v)==v).astype(int) for v in a[:r])%2
 assert T.sum()==640
 R=np.loadtxt(f'c{n}',int)
 A=[];bases=[];pts=[]
 for a,b,c,i in R:
  h=par(X&a)+2*par(X&b)+4*par(X&c)
  assert not T[h==i].any()
  A.append(h[:1<<d]==i)
  u=[]
  for j in np.flatnonzero(h==0):
   if j not in span(u):u.append(int(j))
  bases.append(u)
  pts.append([np.flatnonzero(h==z)[0] for z in range(8)])
 U=np.array(bases);D=np.array(pts)
 I,J=np.tril_indices(8,-1)
 p0=D[:,:,None];p1=p0^U[:,None,:];p2=p1[:,:,I]^U[:,None,J]
 def pol(q):
  h=q[p1]
  return (h[:,:,I]^h[:,:,J]^q[p2]^q[p0]).dot(1<<np.arange(28))
 P=pol(T)
 M=np.zeros((len(A),56),np.int32)
 for j,(a,b) in enumerate(zip(*np.tril_indices(11,-1))):
  M[:,j]=(((U[:,I]>>a&U[:,J]>>b)^(U[:,J]>>a&U[:,I]>>b))&1).dot(1<<np.arange(28))
 def get(g):
  g=np.array(g,dtype=np.int64)
  if g.ndim==0:
   return P^np.bitwise_xor.reduce(M*((g>>np.arange(56))&1),1)[:,None]
  F=np.empty((len(g),len(A)),np.int32)
  p=P.astype(np.int32)
  ct.CDLL('./pair.so').go(len(g),len(A),*[ct.c_void_p(y.ctypes.data)for y in (g,M,p,F)])
  return F
 return d,np.array(A,int),get
def phases(n,d):
 for s in open('p'+n):
  a,b,_=s.split(':')
  k,g,*v=map(int,a.split())
  for i in range(k):
   j=d+2*i+1;g^=1<<(j*(j+1)//2-1)
  for i,w in enumerate(v):
   j=d+2*k+i;g^=w<<(j*(j-1)//2)
  f=tuple(tuple(map(int,t.split('.')))for t in b.split())
  yield g,(f,2*k+len(v)<11-d)
@cache
def budget(free):
 f,u=free
 hs=np.cumsum([16*x for x,y in f for j in range(y)]+[0]*2048)
 d=np.arange(282,1002,2)
 e=hs[1023+d//2]//32-128-4*d
 b=4*(d-281)//3
 if f==((4,1024),) and u:b=np.arange(0,280,2);e=np.minimum(796-3*b,(6168-30*b)//9)
 assert e[-1]<144 and e.max()<=1000 and np.all(np.diff(e)<=0)
 ok=e>=144
 return b[ok],e[ok]
def costs(n):
 d,A,get=prepare(n)
 f=defaultdict(list)
 for g,z in phases(n,d):f[z].append(g)
 return d,A,get,f

def test(p,h,hi):
 r=np.ascontiguousarray(p[np.argsort(-h)],np.int32)
 return lib.test(ct.c_void_p(r.ctypes.data),len(h),hi)
def one(n):
 d,A,get,f=costs(n)
 out=[]
 Ff=np.empty((9**5,857),np.int16)
 for i in np.arange(9**5):
  r=[i//9**j%9 for j in range(5)]
  if sum(r)!=8:continue
  M=np.array(r)@E.Y
  Ff[i]=np.array(sj.weights+[999])[np.vstack([M[:,None]<=np.arange(144,1001),np.ones((1,857),bool)]).argmax(0)]
 inc=A.sum(0).max()
 for z,gs in f.items():
  b,e=budget(z)
  F=get(gs)
  for hh,gg in zip(F,gs):
   H,m=np.unique(hh,return_counts=True)
   y=Ff[H[:,None],e-144]
   ok=(b>=y.max(0))&(inc*b>=m@y)
   if not ok.any():continue
   hi=int(e[np.argmax(ok)])
   lo=test(get(gg),hh,hi)
   if lo>hi:continue
   ok &= (e>=lo)
   out.append((gg,z,hi,b[ok][-1].item(),int(lo)))
 return d,A,get,out,sum(map(len,f.values()))
def masks(n,d):
 return np.array([span([int(a),int(b),int(c)])for a,b,c,i in np.loadtxt('c'+n,int)])
def fac(g,d):
 v=[]
 for i in range(d,11):
  h=g>>(i*(i-1)//2)&((1<<i)-1)
  if h and h<(1<<d):v.append(h)
 return span(v)[1:]
def join(n,r,x,need,R=None):
 # Join each point of a rank-six section of a selected cut with its translates along the
 # radical of the polar.  The polar is written in the direction basis u of the cut, so the
 # radical code c stands for the binary sum of the u[e] with bit e of c.  (An integer sum was
 # used here before January 2027.  It differs when basis vectors overlap, see join_control.)
 if R is None:R=np.loadtxt('c'+n,int)
 edges={}
 X=np.arange(2048)
 first=None
 for a,b in zip(R[need],x[need]):
  i,j,k,_=a
  h=par(X&i)+2*par(X&j)+4*par(X&k)
  u=[]
  for y in np.flatnonzero(h==0):
   if y not in span(u):u.append(int(y))
  assert len(u)==8
  if first is None:first=h
  for l,g in enumerate(b):
   v=np.flatnonzero(h==l)
   if len(rad(int(g)))!=3:continue
   for code in rad(int(g))[:2]:
    z=0
    for e,y in enumerate(u):
     if code>>e&1:z^=y
    assert z and h[z]==0
    if z not in edges:edges[z]=np.zeros(2048,bool)
    edges[z][v]=True
 A=np.arange(2048)
 while True:
  old=A.copy()
  for k,b in edges.items():
   A[b]=np.minimum(A[b],A[X[b]^k])
  A=A[A]
  if (A==old).all():break
 return A,first,len(edges)

def rk3(L,d,v):
 b=1<<(int(v).bit_length()-1)
 J=set()
 for t in L:
  if t&b:
   for i in range(d):
    if v>>i&1 and not t>>i&1:J^={(t^b)|(1<<i)}
  else:J^={t}
 def rankmap(op):
  m=[sum(1<<op(t,1<<i) for t in J if op(t,1<<i)>=0)for i in range(d)if b!=1<<i]
  return rank(m)
 return rankmap(lambda t,k: t^k if t&k else -1), d-1-rankmap(lambda t,k:t|k if not t&k else -1)
@cache
def three(n,g,L,d,m):
 assert d==8 and all(rk3(L,d,v)[1]==0 for v in m)
 assert rank([sum(1<<(t^k) for t in L if t&k)for k in (1<<i for i in range(8))])>6
 if n=='3':return True
 X=np.arange(256)
 k=int(Path('gen'+n+'.in').read_text().split()[1])
 T=sum(((X&t)==t).astype(int)for t in map(int,Path('gen'+n+'.in').read_text().split()[2:2+k]))%2
 Q=T.copy()
 for j,(h,k) in enumerate(zip(*np.tril_indices(8,-1))):
  if g>>j&1:Q^=X>>h&X>>k&1
 F=sum(par(X&v)<<i for i,v in enumerate([m[0],m[1],m[3]]))
 V=[]
 for i in range(8):
  if T[F==i].sum()>16:return False
  R=Q[F==i]
  if any(t.bit_count()>2 for t in anf(R)):return False
  v=[j for j in range(1,32) if np.all((R^R[np.arange(32)^j])==(R[0]^R[j]))]
  if len(v)!=1:return False
  V.append(v[0])
 return max(Counter(V).values())<=4
def mixed_x11(x,r,e,Y,coupled):
 # Half-ranks 3 six times and 2 twice. This test assumes each coupled
 # direction in these cuts has projected derivative lower bound >=112.
 for j in np.flatnonzero((r==3).sum(1)==6):
  Q=x[j,r[j]==3]
  P=x[j,r[j]==2]
  assert len(P)==2
  if coupled[j]:
   Y[j,e<=680]=np.maximum(Y[j,e<=680],16)
  def strong(p,q):
   D=sj.div(int(p))^sj.div(int(q))
   return 2+2*sj.rk(D)+sj.rk(D,2)>=32
  if not all(strong(p,q) for p in P for q in Q):continue
  if coupled[j]:
   Y[j,e<=536]=np.maximum(Y[j,e<=536],28)
  elif max(Counter(rad(int(q)) for q in Q).values())<=2:
   Y[j,e<528]=np.maximum(Y[j,e<528],28)
def join_control():
 # Known answer.  The normals x0+x1+x2, x8, x9 give the direction basis 3,5,8,16,32,64,128,1024
 # of section 0, whose first two vectors overlap.  The polar with pairs (3,0),(3,1),(5,4),(7,6)
 # has radical codes 3,4,7, that is, the directions 3^5=6 and 8.  Each point of section 0 must
 # join exactly its translates by 6, 8, and 14.  The integer sum 3+5=8 would lose the direction 6.
 R=np.array([[7,256,512,0]])
 p=sum(1<<(i*(i-1)//2+j) for i,j in ((3,0),(3,1),(5,4),(7,6)))
 assert rad(p)==(3,4,7) and 3+5!=3^5
 P,h,l=join('',None,np.array([[p]+[0]*7]),np.array([True]),R)
 X=np.arange(2048)
 v=np.flatnonzero(h==0)
 assert l==2 and all(np.all(P[v]==P[v^t]) for t in (6,8,14))
 assert len(set(P.tolist()))==2048-256+64
def verify_period(n,g,x,r,need):
 # Every rank-six section in each selected cut is invariant along its radical, so C is constant
 # on the classes of join.  A period t of the classes is then a period of C.  Since C+R has
 # degree at most four, the derivative of R along t would have degree at most three.  One period
 # whose derivative of R has degree at least four is a contradiction.
 P,t,l=join(n,r,x,need)
 X=np.arange(2048)
 d,k,*a=map(int,Path('gen'+n+'.in').read_text().split())
 M=set(a[:k])
 M^={int((1<<int(i))|(1<<int(j))) for z,(i,j)in enumerate(zip(*np.tril_indices(11,-1)))if g>>z&1}
 B=sum(((X&(a|b))==(a|b)).astype(int)for a,b in combinations(M,2))%2
 per=[s for s in range(1,2048) if np.all(P==P[X^s])]
 good=[s for s in per if max([i.bit_count()for i in anf(B^B[X^s])]+[0])>=4]
 print("Period",n,g,"cuts",int(np.sum(need)),"classes",len(set(P.tolist())),"periods",len(per),
       "with derivative of degree at least four",len(good),"least",min(good) if good else None,
       "mask 2 is a period",2 in per,flush=True)
 assert good

def seven(x,r):
 a=(r==3).sum(1)==7
 assert a.sum()==72 and np.all((r[a]==2).sum(1)==1)
 for p,u in zip(x[a],r[a]):
  Q=p[u==3];p4=int(p[u==2][0])
  assert sum(rank(rows(p4)+rows(int(k)))==6 for k in Q)<=2
  assert max(Counter(rad(int(k))for k in Q).values())<=2
  for V in combinations(Q,6):
   Y=sum((rad(int(k)) for k in V),())
   assert rank(Y)>4 or (rank(Y)==4 and any(not nonzero(int(k),Y) for k in V))
 return a

def exclude(b,e,A,y,n,g):
 global cursor
 if y.max()>b or y.sum()>b*A.sum(0).max():return
 cap=2048//A.shape[1]
 if building:
  from scipy.optimize import linprog
  val=linprog(np.ones(A.shape[1]),-A,-y,bounds=(0,cap))
  assert val.success and val.fun>b+1e-5,(n,g,b,e,val.fun)
  p=np.rint(-val.ineqlin.marginals*100000).astype(np.int64)
  certs.append([[int(i),int(p[i])]for i in np.flatnonzero(p)])
 else:
  p=np.zeros(len(A),np.int64)
  for i,j in certs[cursor]:
   assert 0<=j<=100000000
   p[i]=j
 assert p@y-cap*np.maximum(p@A-100000,0).sum()>b*100000,(n,g,b,e)
 cursor+=1

countcached=cache(counts)
def prove(n):
 d,A,get,out,gs=one(n)
 before=cursor
 cnt=[0,0]
 for g,z,hi,_,lo in out:
  x=get(g);r=sj.ranks(x)
  b,e=budget(z)
  ok=(e>=lo)&(e<=hi)
  b,e=b[ok],e[ok]
  assert np.all(np.diff(b)>=0) and np.all(np.diff(e)<=0)
  Y=np.array([E.J(int(t))[e-144] for t in (9**r).sum(1)])
  all6=np.all(r==3,1)
  m=set(fac(g,d))
  coupled=np.array([bool(set(row)&m) for row in masks(n,d)])
  if (coupled&all6).any():
   k=int(Path('gen'+n+'.in').read_text().split()[1])
   top=[v for v in map(int,Path('gen'+n+'.in').read_text().split()[2:2+k]) if v.bit_count()==3]
   for v in m:
    ctr=Counter(a|1<<i for a in top for i in range(d) if v>>i&1 and not a>>i&1)
    assert any(u%2 for u in ctr.values())
  if e.max()>=768:
   assert b[e>=768].max()<16 and e.max()<804 and all6.any(),(n,g,b.min(),b.max(),e.max())
   if (coupled&all6).any():
    cnt[0]+=1
   else:
    verify_period(n,g,x,r,all6)
    cnt[1]+=1
   b,Y,e=b[e<768],Y[:,e<768],e[e<768]
   if not len(e):continue
  if n=='x6' and g==334390182281216:
   q=seven(x,r)
   for j in range(len(e)):
    y=Y[:,j].copy()
    if e[j]>=720:
     assert b[j]<16 and e[j]<756
     verify_period(n,g,x,r,q)
     cnt[1]+=1
     continue
    y[q]=np.maximum(y[q],32 if e[j]<552 else 24 if e[j]<600 else 16)
    exclude(b[j],e[j],A,y,n,g)
   continue
  if n in ('2','3','5','x6','x11') and all6.any() and m:
   k=int(Path('gen'+n+'.in').read_text().split()[1])
   top=[v for v in map(int,Path('gen'+n+'.in').read_text().split()[2:2+k]) if v.bit_count()==3]
   Z={v:rk3(top,d,v) for v in m}
   M={v:112 if a==6 and t==0 else 128 if a>=7 and t==0 else 96 if a>=5 else 64 for v,(a,t) in Z.items()}
   mu=[max([0]+[M[u]for u in row if u in m])for row in masks(n,d)]
   if n=='x11' and g in (2252422600722688,2252424748206336):
    assert min(M.values())>=112
    mixed_x11(x,r,e,Y,coupled)
  else:mu=[64 if j else 0 for j in coupled]
  if all6.any():
   for j in np.flatnonzero(all6):
    a,h=countcached(tuple(map(int,x[j])))
    if mu[j]:
     l=min(24*k+max(32*(8-k),mu[j]) for k in range(h+1))
     f=min(224,min(16*(a-k)+28*(8-a-i)+max(32*k+40*i,mu[j]) for k in range(a+1) for i in range(9-a)))
     Y[j]=np.maximum(Y[j],np.select([e>=3*l,e>=3*f,e>=576],[16,24,28],default=32))
    Y[j]=np.maximum(Y[j],np.select([e>=3*(256-8*h),e>=3*(224-12*a),e>=576],[16,24,28],default=32))
  if n in ('3','5') and len(m)==7 and all6.any() and three(n,g,tuple(top),d,tuple(sorted(m))):
   ok=~((b>=128)&(e<=412)) if n=='3' else ~((b<=105)&(e<768)&(3*b+e<=796))
   b,e,Y=b[ok],e[ok],Y[:,ok]
  for i in range(len(e)):
   if i+1<len(e) and np.array_equal(Y[:,i],Y[:,i+1]):continue
   exclude(b[i],e[i],A,Y[:,i],n,g)
 print("Tests",n,len(A),gs,len(out),cnt,cursor-before,flush=True)


def boundary():
 def fails(N, weight, peak):
  t=(N-2*weight)**2
  a,b=N//8,N//4
  return (t-a*N)*(b*N-t)+N*(N-a)*(N-b)>peak**2*(N*N-t)
 L=[m for m in range(256,321,8) if not fails(2048,640,1280-4*m)]
 assert L==[256,264,272,280,288]
 assert all(fails(1024,m,2*m-512) for m in L)
 x=np.arange(64)%8;y=np.arange(64)//8
 u=((x==0)^(y==0)).astype(int)
 W=wh(1-2*u)
 out=[]
 for r,a,b in product(range(4),range(8),range(8)):
  v=u^par(x&y&((1<<r)-1))^par(x&a)^par(y&b)
  V=wh(1-2*v)
  if abs(V[0])==20 and max(abs(W[1:])+abs(V[1:]))<=16:
   out.append((r,a,b,int(V[0])))
 assert out==[(3,0,0,-20)]
 w=wh(1-2*np.r_[u,u^par(x&y)^1])
 assert w[0]==56 and Counter(abs(w[1:]))=={0:28,8:63,16:36}
 assert 128**2-40**2>28*16**2+63*8**2
 print("First variance comparison",L,"second split at 288",out,flush=True)

def write_model(n,t,H):
 V,o=H.solve(t,True)
 assert 2048*t.sum()==640*len(t) and max(i.bit_count() for i in anf(t))==3
 assert rank([int(j)for j in np.flatnonzero(wh(1-2*t))])==H.d
 if not n.startswith('x'):assert max(abs(wh(1-2*t)[1:]))*8==len(t)
 print("Model",n,H.d,o,anf(t),flush=True)
 with open('gen'+n+'.in','w') as f:
  print(H.d,len(anf(t)),*anf(t),len(V),*sum(map(list,V),[]),0,file=f)

if __name__=='__main__':
 os.chdir(sys.argv[1])
 building='--generate' in sys.argv
 certs=[] if building else json.loads(certfile.read_text())
 cursor=0
 lib=ct.CDLL("./pair.so");lib.setup()
 join_control()
 boundary()
 C=classify()
 assert len(C)==11
 names=[]
 for i,(t,H) in enumerate(C):
  names.append(str(i))
  write_model(str(i),t,H)
 for i in (9,10,11,6):
  t=extra(i)
  assert np.array_equal(np.tile(t,2048//len(t)),check_triples640.model(i))
  names.append('x'+str(i))
  write_model(names[-1],t,Search(t))
 print("Tests by model, cuts, phases after spectrum, after pairs, direct and propagated periods, integer certificates",flush=True)
 for n in names:
  for kind,argv in [('p',['./phase',str(flag(n))]),('c',['./cuts'])]:
   with open('gen'+n+'.in')as src,open(kind+n,'w')as dst:
    result=subprocess.run(argv,stdin=src,stdout=dst,stderr=subprocess.PIPE,text=True,check=True)
    if kind=='p':print("Cover",n,result.stderr.splitlines()[-1],flush=True)
  prove(n)
 assert cursor==len(certs)
 if building:certfile.write_text(json.dumps(certs,separators=(',',':')))
 print("Strict integer inequalities",cursor)
