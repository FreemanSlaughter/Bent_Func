"""Phase checks for the four minimum-192 classes at weight 656. See medium656lo.md."""
import numpy as np
from check_planes448 import wh
from check_r10pairs import rank,sq
from check_pencil656lo import models,word as fullword
from check_small656lo import cuts,data,budget,BASE
from collections import Counter
from functools import cache
from itertools import combinations,product
from pathlib import Path
import sys,subprocess
import ctypes as ct
Z=[(1,2,0,0)]
SMALL=[32,48,56,60]
R=[0,64,96,112,120]
# Flat spectrum: 3(b+c)+4z1<=LIMIT3, hence b+c<=LIMIT.
LIMIT3=4*(480-BASE)
LIMIT=LIMIT3//3
assert (LIMIT3,LIMIT)==(768,256)
PAIRS=list(combinations(range(4),2))
@cache
def Tv(i):
 d,M=models[i];N=1<<d
 x=np.arange(N)
 r=fullword(M)[:N]
 assert (fullword(M)==r[np.arange(2048)%N]).all()
 gens=[]
 for t in range(1,N):
  D=(r^r[t^x]); z=wh(D)
  if not z[0]:continue
  for a in np.flatnonzero(abs(z)==z[0])[1:]:gens.append((t,int(a)))
 return d,M,gens,r
def block(d,pred):
 r=0;m=0
 for i in range(d):
  for j in range(i):
   if pred(i,j):m|=1<<r
   r+=1
 return m
# First projection: products avoiding z,u. For V2 also avoid a and the products inside b,c,d.
pred={i:(lambda a,b:b>=2) for i in ('V1','V3','V4')}
pred['V2']=lambda a,b:b>=3 and not a<=5
def generate(gen,path,d0,d,M,G,blk,nsel=8,cap=128):
 vals=[d0,blk,nsel,cap,d,len(M),*M,len(G),*sum(map(list,G),[]),0,len(Z),*sum(map(list,Z),[])]
 with path.open('w') as out:
  result=subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=out,stderr=subprocess.PIPE)
 return tuple(map(int,result.stderr.splitlines()[-1].split()[-2:]))
def floors(d,Y,args,base=BASE):
 """Budget rows (b,e) allowed by the primary cut, and the least e at each A=0,2,...,128."""
 f,t,k,g,v=args
 X=np.zeros((1,65),np.int32)
 uz=np.array([*v,0,0,0,0,0],np.int32)
 rt=np.array(t,np.int32)
 lib.forms(1,k,d,ct.c_uint64(g),ct.c_void_p(Y.ctypes.data),ct.c_void_p(uz.ctypes.data),ct.c_void_p(rt.ctypes.data),ct.c_void_p(X.ctypes.data))
 b,c=budget(f,base)
 l=np.minimum.accumulate(X[0])
 m=2*np.searchsorted(-l,-c)
 m[m>=130]=999
 ok=b>=m
 return [(int(x),int(y)) for x,y in zip(b[ok],c[ok])],[int(x) for x in X[0]]
def phase(i,k,g,v):
 d,M,G,T=Tv(i);t=np.arange(2048);q=T[t%(1<<d)].copy()
 for a in range(d):
  for j in range(a):
   if g&1:q^=t>>a&t>>j&1
   g>>=1
 for j in range(k):q^=t>>(d+2*j)&t>>(d+2*j+1)&1
 for j,u in enumerate(v):q^=np.bitwise_count(t&u).astype(int)&(t>>(d+2*k+j))&1
 return q
def pol9(q):
 return [{(1<<j)|(1<<k) for j,k in combinations(range(9),2) if q[t]^q[t^(4<<j)]^q[t^(4<<k)]^q[t^(4<<k)^(4<<j)]} for t in range(4)]
def rows9(P):
 return [sum(x^a for x in P if x&a) for a in (1<<i for i in range(9))]
def rk(g,j,m=9):
 return rank([sum(1<<(x|y) for y in g if not x&y)for x in range(1,1<<m)if x.bit_count()==j])
def low(v):
 """Least allowed weight that is at least v."""
 for w in SMALL:
  if v<=w:return w
 return max(v,64)
# The coupled direction.
def U(n,w,v):
 """Inactive derivative ones on a label with n inactive quotient points and residue half-rank w,
 when the derivative polar and its sum with the residue polar have half-rank at least v."""
 if v<=0:return 0
 return max(0,n//2-64//(1<<v)-64//(1<<max(v,w-v)))
def beta_floor(r,s,j,t,n,w):
 I=[i for i in (1,2,3) if i!=j]
 def p(i,k):
  m,l=[h for h in range(4) if h not in (i,k)]
  return min(r[i]+r[k],r[m]+r[l])
 c1=U(n[j],w[j],1)+sum(U(n[i],w[i],t-s-p(i,0)) for i in I)
 c2=sum(U(n[i],w[i],t-min(s+p(i,0),p(i,j))) for i in I)
 return min(c1,c2)
def stationary(j,n,w,t=3,azero=(64,88),partner=32,z1=32):
 """Least 3(A+beta+c)+4z1 for positive A when the common contraction vanishes, without and with a C zero.
 j is the nonzero label where the slope vanishes. With a zero, A is at least azero[0], at least azero[1]
 if its derivative is nonzero, every other C weight is at least partner, and 4z1 is at least z1."""
 best=[10**9,10**9]
 for ze in (0,1):
  for s in range(5):
   for r in product(range(5),repeat=4):
    if sum(r)<w[j]:continue
    if ze and 0 not in r:continue
    if ze:
     d=sum(max(R[x],partner) for x in r)-partner
     a=max(azero[0],R[s])
     if s:a=max(a,azero[1])
    else:
     d=sum(max(R[x],32) for x in r)
     a=max(32,R[s])
    best[ze]=min(best[ze],3*(a+beta_floor(r,s,j,t,n,w)+d)+z1*ze)
 return best
def residue(i):
 """Inactive quotient counts and residue half-ranks on the three nonzero labels."""
 d,M,G,T=Tv(i);y=np.arange(256)
 n={j:int((T[(4*y+j)%len(T)]==0).sum()) for j in (1,2,3)}
 w={j:rank(rows9(pol9(T[np.arange(2048)%len(T)])[j]))//2 for j in (1,2,3)}
 return n,w
def common_cubic(i):
 """Two cubics with one nonzero cubic part cannot vanish on two inactive sets."""
 d,M,G,T=Tv(i);y=np.arange(256)
 assert d==10
 L=[m for m in range(256) if m.bit_count()<=2]
 H=[m for m in range(256) if m.bit_count()==3]
 assert (len(L),len(H))==(37,56)
 out=[]
 for S in combinations((1,2,3),2):
  rows=[]
  for h,j in enumerate(S):
   for z in np.flatnonzero(T[4*y+j]==0):
    z=int(z)
    rows.append(sum(1<<k for k,m in enumerate(H) if m&z==m)|sum(1<<k for k,m in enumerate(L) if m&z==m)<<(56+37*h))
  out.append((rank(rows),rank([r>>56 for r in rows])))
 return out
def moving(hr,D,limit=LIMIT,beta=16):
 """Weights (A,d0,d1,d2,d3) allowed when the common contraction along h is nonzero."""
 Wt=SMALL+list(range(64,limit,2))
 found=[]
 def single(A,i,d):
  if hr[i]==4:return A+d>=124
  if (A==32 and d<=60) or (d==32 and A<=60):return False
  if A==48 and d==48:return False
  return 256*(A+d)-A*d>=256*64
 def pair(i,j,x,y):
  a1,a2=D[PAIRS.index((i,j))]
  fl=2*(1+a1+a2)
  if x==32 and y==32 and a1>=6:return False
  if 32 in (x,y) and max(x,y)<min(64,low(fl)):return False
  return 256*(x+y)-x*y>=256*low(fl)
 for A in Wt:
  if A+beta+4*32>limit:break
  def go(ds,total):
   k=len(ds)
   if k==4:
    found.append((A,tuple(ds)));return
   for d in Wt:
    if total+d+32*(3-k)+beta>limit:break
    if single(A,k,d) and all(pair(l,k,ds[l],d) for l in range(k)):go(ds+[d],total+d)
  go([],A)
 return found
def pattern(i,args):
 """Half-ranks of the four phase polars and multiplication ranks of the six differences of divided squares."""
 f,t,k,g,v=args
 q=phase(i,k,g,v)
 P=pol9(q);hr=tuple(rank(rows9(p))//2 for p in P)
 assert hr==t[0]
 G=[sq(p) for p in P]
 D=tuple((rk(G[a]^G[b],1),rk(G[a]^G[b],2)) for a,b in PAIRS)
 return q,P,hr,D
def coupled(i,recs):
 """The coupled-direction argument for V1, V3, V4."""
 n,w=residue(i)
 assert n=={'V1':{1:160,2:160,3:120}}.get(i,{1:160,2:144,3:136})
 assert w=={'V1':{1:2,2:2,3:4}}.get(i,{1:2,2:3,3:4})
 # A=0: all four C weights at least 64 and one varying section at least 88.
 assert 3*(88+3*64)>LIMIT3
 st={j:stationary(j,n,w) for j in (1,2,3)}
 assert min(map(min,st.values()))>LIMIT3
 cc=common_cubic(i)
 assert cc==[(128,72)]*3
 keys=Counter();worst=99;a1min=99;wide=0
 x=np.arange(2048)
 for args,rows,X in recs:
  f,t,k,g,v=args
  # Flat spectrum and one free direction coupled to z or u.
  assert f==((4,1024),) and k==0 and v in ((1,),(2,)) and Tv(i)[0]==10
  q,P,hr,D=pattern(i,args)
  assert ((q^q[x^1024])==(x>>(v[0].bit_length()-1)&1)).all()
  assert sorted(hr) in ([3,3,3,3],[3,3,4,4])
  # h lies in every radical
  assert all(not any(m&256 for m in p) for p in P)
  keys[(hr,D)]+=1
 for (hr,D),cnt in keys.items():
  a1min=min(a1min,min(a for a,b in D))
  worst=min(worst,min(max(1+a+b for (p,q),(a,b) in zip(PAIRS,D) if l in (p,q)) for l in range(4)))
  assert not moving(hr,D)
  # Control: count the patterns that would pass with the allowance b+c<=264 of weight 640.
  wide+=bool(moving(hr,D,limit=264))
 assert a1min>=7 and worst>=38 and wide>0
 print(i,'coupled records',len(recs),'rank patterns',len(keys),'stationary minima',st,'common cubic ranks',cc[0],'least a1',a1min,'least best partner 1+a1+a2',worst,'patterns passing at the 640 allowance',wide,flush=True)
def image(P):
 sp={0}
 for r in rows9(P):sp|={x^r for x in sp}
 return sp
def wedge(forms):
 res={0}
 for fm in forms:
  new=set()
  for mask in res:
   for b in range(9):
    if fm>>b&1 and not mask>>b&1:new^={mask|1<<b}
  res=new
 return res
def isolated(i,recs):
 """V2: at A=32 the volume K lies in three polar images."""
 out=[]
 for args,rows,X in recs:
  f,t,k,g,v=args
  assert f==((8,16),(4,960)) and t==((3,3,3,3),) and k==0 and v==()
  # Budget rows. A is at most b<=34 and A=0 needs e>=768, so A=32 and c<=202.
  assert rows==[(32,608),(34,600)] and X[0]>608 and X[16]<=608
  cmax=max(e for b,e in rows)//3
  assert cmax==202 and 2*64+2*48>cmax
  q,P,hr,D=pattern(i,args)
  assert hr==(3,3,3,3)
  G=[sq(p) for p in P]
  Wd=[image(p) for p in P];dims=[]
  for tr in combinations(range(4),3):
   I=set.intersection(*[Wd[x] for x in tr])
   d=len(I).bit_length()-1
   assert len(I)==1<<d and d<=4
   if d==4:
    basis=[]
    for x in sorted(I):
     if x and rank(basis+[x])>len(basis):basis.append(x)
    K=wedge(basis)
    assert rk(K,1)==5 and all(K^Gi for Gi in G)
    fl=[low(2*(1+rk(K^Gi,1)+rk(K^Gi,2))) for Gi in G]
    # Three of the four weights would have to be below 64.
    assert sum(x<64 for x in fl)<3
    dims.append((d,tuple(fl)))
   else:dims.append((d,))
  out.append(tuple(dims))
 print(i,'records',len(recs),'dimensions of triple intersections, with weight floors in dimension four',dict(Counter(out)),flush=True)
def canon(t):
 return min(tuple(t[0][j^s] for j in range(4)) for s in range(4))
def spot(i,folder,n=300):
 """Random phases lie in orbits whose invariants occur in the cover."""
 d,M,G,T=Tv(i)
 known={(f,canon(t)) for f,t,k,g,v in data(folder/(i+'.out'))}
 rng=np.random.default_rng(2000+d+len(M)+sum(M))
 x=np.arange(2048);f0=T[x%len(T)]
 pairs=[(a,b) for a in range(11) for b in range(a)]
 out=[]
 for family in range(2 if d==10 else 1):
  seen=set();used=0
  for _ in range(n):
   q=f0.copy()
   for (a,b),e in zip(pairs,rng.integers(0,2,55)):
    # Second family: the free bit is coupled to one random core covector.
    if e and (family==0 or a<10):q^=x>>a&x>>b&1
   if family:
    lam=int(rng.choice([1,2,3,int(rng.integers(1,1024))]))
    q^=(x>>10)&(np.bitwise_count(x&lam).astype(int)&1)
   H=abs(wh(1-2*q))
   f=tuple((int(a)//16,int(c)) for a,c in sorted(Counter(H.tolist()).items(),reverse=True) if a)
   if int(np.sort(H)[::-1][:1024+BASE//2].sum())//16<8*(32+BASE+36):continue
   t=tuple(10-int(max(abs(wh(1-2*q[(x&3)==j])))).bit_length() for j in range(4))
   used+=1
   assert (f,canon((t,))) in known
   seen.add((f,canon((t,))))
  out.append((used,len(seen)))
 print(i,'random phases',n,'per family, (passing the preliminary test, distinct invariants)',out,'of',len(known),flush=True)
def run(i,gen,folder):
 d,M,G,T=Tv(i)
 total,expected=generate(gen,folder/(i+'.out'),BASE,d,M,G,block(d,pred[i]))
 Y=cuts(d,Z,T)
 cnt=passed=0;recs=[]
 for args in data(folder/(i+'.out')):
  cnt+=1
  if not len(budget(args[0],BASE)[0]):continue
  passed+=1
  rows,X=floors(d,Y,args)
  if rows:recs.append((args,rows,X))
 assert cnt==expected
 print(i,total,cnt,passed,len(recs),flush=True)
 return (total,cnt,passed,len(recs)),recs
def reselect(i,gen,folder,recs,nsel,cap):
 """A second choice of stabilizer products gives the same invariants and survivor patterns."""
 d,M,G,T=Tv(i)
 def shifted(args):
  q,P,hr,D=pattern(i,args)
  E=dict(zip(PAIRS,D))
  return min((args[0],args[4],tuple(hr[j^s] for j in range(4)),tuple(E[tuple(sorted((a^s,b^s)))] for a,b in PAIRS)) for s in range(4))
 keys={(f,canon(t)) for f,t,k,g,v in data(folder/(i+'.out'))}
 base={shifted(args) for args,rows,X in recs}
 total,expected=generate(gen,folder/(i+'alt.out'),BASE,d,M,G,block(d,pred[i]),nsel,cap)
 Y=cuts(d,Z,T)
 other=set();keys2=set();n=0
 for args in data(folder/(i+'alt.out')):
  keys2.add((args[0],canon(args[1])))
  if not len(budget(args[0],BASE)[0]):continue
  if floors(d,Y,args)[0]:other.add(shifted(args));n+=1
 assert keys==keys2 and base==other
 print(i,'second selection',nsel,cap,'cover',total,expected,'survivors',n,'invariants',len(keys2),'survivor patterns',len(other),'as before',flush=True)
def regression(gen,folder):
 """The generator reproduces two recorded cover counts at weight 640."""
 import check_nine640high as old
 for idx,row in ((5,(537414,390598)),(4,(546575,396950))):
  d,M,Zs,G,r=old.Tv(idx)
  vals=[282,block(d,lambda a,b:b>=2),8,128,d,len(M),*M,len(G),*sum(map(list,G),[]),0,len(Zs),*sum(map(list,Zs),[])]
  result=subprocess.run([gen],input=' '.join(map(str,vals))+'\n',text=True,check=True,stdout=subprocess.DEVNULL,stderr=subprocess.PIPE)
  got=tuple(map(int,result.stderr.splitlines()[-1].split()[-2:]))
  assert got==row
  print('640 regression',old.models[idx][1],*got,flush=True)
def controls():
 # The stationary scan reproduces the recorded minima of A+beta+c at 608 and at 640.
 old=dict(azero=(32,32),partner=48,z1=0)
 n,w={1:160,2:160,3:144},{1:2,2:2,3:3}
 assert [[x//3 for x in stationary(j,n,w,**old)] for j in (1,2,3)]==[[304,288],[304,288],[320,304]]
 n,w={1:160,2:144,3:144},{1:2,2:3,3:3}
 assert [[x//3 for x in stationary(j,n,w,**old)] for j in (1,2,3)]==[[304,288],[320,304],[320,304]]
 # A planted pattern whose pair differences are volumes passes the low-weight comparison.
 assert (64,(32,32,32,32)) in moving((3,3,3,3),((5,10),)*6)
 # Weak pair ranks pass at 656. Strong ones need the larger allowance of weight 640.
 assert (64,(32,48,48,48)) in moving((3,3,3,3),((7,16),)*6)
 assert not moving((3,3,3,3),((9,22),)*6) and moving((3,3,3,3),((9,22),)*6,limit=264)
 print('controls passed',flush=True)
if __name__=='__main__':
 gen,path,out=sys.argv[1:]
 lib=ct.CDLL(path)
 folder=Path(out)
 controls()
 regression(gen,folder)
 table={}
 for i in models:
  table[i],recs=run(i,gen,folder)
  if i=='V2':isolated(i,recs)
  else:coupled(i,recs)
  if i=='V1':reselect(i,gen,folder,recs,4,32)
  spot(i,folder)
 assert table=={'V1':(16531,15322,15322,44),'V2':(560146,559263,559263,6),'V3':(1970584,1909084,1909084,975),'V4':(1145607,1100419,1100419,558)}
 print('All four classes are excluded.')
