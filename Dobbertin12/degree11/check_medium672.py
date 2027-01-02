"""Weight 672. Phase cover, coupled directions and volume test. See pencil672.md."""
from itertools import combinations
from check_high640 import spaces
from collections import Counter
from functools import cache
from check_r10pairs import rank
import numpy as np
from pathlib import Path
import json,sys,subprocess
from pencil672 import MODELS
import check_medium656lo as E
import check_small656lo as S
E.models=MODELS
EXTRA=json.loads(Path(__file__).with_name('p672extra.json').read_text())

def run(i,gen,filt,folder):
    d,M,G,r=E.Tv(i)
    blk=E.block(d,lambda a,b:b>=2)
    if i in (10,13):blk=E.block(d,lambda a,b:b>=2 and a!=4 and b!=4)
    if i==26:blk=E.block(d,lambda a,b:b>=2 and a>5)
    extra=EXTRA.get(str(i),[])
    assert all(all(np.bitwise_xor.reduce([m[j] for j in range(d)if m[i]>>j&1])==1<<i for i in range(d)) for m in extra)
    vals=[296,blk,8,128,d,len(M),*M,len(G),*sum(map(list,G),[]),len(extra),*sum(extra,[]),1,1,2,0,0]
    entry=folder/f'p{i}.in'
    with entry.open('w') as f:print(d,1,*S.cuts(d,E.Z,r),file=f)
    with (folder/f'p{i}.left').open('w') as f:
        p=subprocess.Popen([gen],stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
        p.stdin.write(' '.join(map(str,vals))+'\n')
        p.stdin.close()
        out=subprocess.run([filt,str(entry)],stdin=p.stdout,stdout=f,text=True,check=True,stderr=subprocess.PIPE)
        p.stdout.close()
        code=p.wait()
        a=p.stderr.read()
        assert code==0,a[-500:]
        total,kept=map(int,a.splitlines()[-1].split()[-2:])
        control,surv=map(int,out.stderr.split())
        assert control==kept
    return total,kept,surv

def common(i):
 """Rank increase from the shared cubic columns on all three sets and each pair."""
 d,M,G,T=E.Tv(i);y=np.arange(256)
 L=[m for m in range(256) if m.bit_count()<=2]
 H=[m for m in range(256) if m.bit_count()==3]
 out=[]
 for S in [(1,2,3),*combinations((1,2,3),2)]:
  rows=[]
  for h,j in enumerate(S):
   for z in np.flatnonzero(T[(4*y+j)%len(T)]==0):
    z=int(z)
    rows.append(sum(1<<k for k,m in enumerate(H) if m&z==m)|sum(1<<k for k,m in enumerate(L) if m&z==m)<<(56+37*h))
  out.append(rank(rows)-rank([r>>56 for r in rows]))
 return out
@cache
def moves(hr,D,beta):return E.moving(hr,D,limit=246,beta=beta)

def ops(G,bit):
 x=0
 while bit:
  b=bit&-bit;bit^=b
  for y in G:
   if not b&y:x^=1<<(b|y)
 return x
def kernels(rows):
 """Kernel of a linear map given by the images of basis vectors."""
 p={};a=[0]
 for i,x in enumerate(rows):
  t=1<<i
  while x:
   j=x.bit_length()
   if j in p:r,y=p[j];x^=r;t^=y
   else:p[j]=(x,t);break
  if not x:a.extend([v^t for v in a])
 return a
def basis(I):
 b=[]
 for t in sorted(I):
  if rank(b+[t])>len(b):b.append(t)
 return b
@cache
def volume_set(D):
 """All possible volumes V if V+D has two or more independent factors."""
 assert E.rk(D,1)>=8
 prod=[ops(D,1<<i) for i in range(9)]
 xx=[0]
 for v in prod:xx+=[y^v for y in xx]
 out=set()
 for n,x in enumerate(xx):
  if not x:continue
  K=kernels([(x&mask)<<b for b,mask in MASKS])
  if len(K)!=32:continue
  assert n in K
  u=[n]
  for z in K:
   if rank(u+[z])>len(u):u.append(z)
  for l in range(16):
   V=frozenset(E.wedge([q^n if l>>j&1 else q for j,q in enumerate(u[1:])]))
   out.add(V)
 return out
MASKS=[(1<<i,sum(1<<j for j in range(512)if not j>>i&1)) for i in range(9)]

@cache
def lower(V):
 """Exterior multiplication by individual variables is a masked shift."""
 if not V:return 0
 x=sum(1<<t for t in V)
 p=[(x&mask)<<b for b,mask in MASKS]
 q=[(v&mask)<<b for j,v in enumerate(p)for b,mask in MASKS[:j]]
 return E.low(2*(1+rank(p)+rank(q)))
def inactive(K,Z):
 total=0
 for p in Z[1:]:
  F=K^E.sq(p)
  prod=set()
  for x in F:
   for y in p:
    if x&y==0:prod^={x|y}
  if prod:total+=8
 return total

def testgeom(P,cap,Z):
 """Check the four possibilities for the smallest section weights."""
 G=[E.sq(p) for p in P]
 W=[E.image(p) for p in P]
 if min(E.rk(G[i]^G[j],1) for i,j in E.PAIRS)<8:return 'pair-rank'
 # A=32
 for tr in combinations(range(4),3):
  I=set.intersection(*[W[j] for j in tr])
  L=[0]
  for b in basis(I):L+=[x^b for x in L]
  assert set(L)==I
  for coords in spaces(len(I).bit_length()-1,4):
   K=E.wedge([L[b] for b in coords])
   vals=[lower(frozenset(K^a))for a in G]
   if 32+sum(max(48,t) for t in vals)+inactive(K,Z)<=cap:return ('A32',vals)
 # A=48+, all nonzero, unless C zero.
 if any(64+sum(lower(frozenset(G[i]^G[j]))for j in range(4))+10<=cap for i in range(4)):return 'zero'
 if all(w==W[0]for w in W):return 'all48'
 # some d_i=32. Since A>=48 there is d_j<=48 (48+32+3*56>246).
 for i in range(4):
  for j in range(4):
   if i==j or lower(frozenset(G[i]^G[j]))>74:continue
   for V in volume_set(frozenset(G[i]^G[j])):
    K=G[i]^V
    a=max(48,lower(frozenset(K)))
    if a+32+3*32>cap:continue
    vals=[lower(frozenset(K^t)) for t in G]
    if vals[j]>48:continue
    if a+sum(max(32,v) for v in vals)+inactive(K,Z)<=cap:return ('pair',i,j,a,vals)
 return 'ok'

def check(i,folder):
 d,M,G,T=E.Tv(i)
 ranks=common(i)
 beta=8 if ranks[0]==56 else 0
 n,w=E.residue(i)
 threshold=min(min(E.stationary(j,n,w)) for j in (1,2,3))
 assert threshold>740
 counts=Counter()
 for ln in (folder/f'p{i}.left').read_text().splitlines():
    a,b,c=ln.split(':')
    k,g,*v=map(int,a.split())
    h,A,B,C=c.split()
    W={0:0}
    for j,u in enumerate(v):W.update({t^u:s^(1<<(d+2*k+j)) for t,s in W.items()})
    hr=tuple(map(int,h))
    assert min(hr)>=3
    q=E.phase(i,k,g,v);P=E.pol9(q)
    assert len({frozenset(p) for p in P})==4
    assert hr==tuple(rank(E.rows9(p))//2 for p in P)
    J=set(W)&{1,2,3}
    if b.strip()=='4.1024' and min(hr)>=3 and J:
        u=min(J);x=np.arange(2048)
        assert np.array_equal(q^q[x^W[u]],np.bitwise_count(x&u)%2)
        G=[E.sq(p) for p in P]
        if min(E.rk(G[s]^G[t],1) for s,t in E.PAIRS)>=6 and beta>=8:
            counts['coupled']+=1
            continue
        D=tuple((E.rk(G[s]^G[t],1),E.rk(G[s]^G[t],2)) for s,t in E.PAIRS)
        if not moves(hr,D,beta):
            counts['coupled']+=1
            continue
    if b.strip() in ('4.1024','8.16 4.960') and hr==(3,3,3,3):
        cap=207 if d+2*k+len(v)<11 and b.strip()=="4.1024" else 246
        result=testgeom(P,cap,E.pol9(T[np.arange(2048)%len(T)]))
        if result=='ok':
            counts['volume']+=1
            continue
        print(i,'residual',ln,result,flush=True)
    else:print(i,'residual',ln,flush=True)
    counts['left']+=1
 assert ranks[0]==56
 print(i,ranks[0],threshold,counts['coupled'],counts['volume'],counts['left'],flush=True)
 return counts

if __name__=="__main__":
 gen,filt,work=sys.argv[1:4]
 folder=Path(work)
 for i in map(int,sys.argv[4:]):
    if gen!='-':
        n,m,b=run(i,gen,filt,folder)
        print(i,n,m,b,flush=True)
    c=check(i,folder)
    if gen!='-':assert sum(c.values())==b
    assert c['left']==(2 if i==10 else 0)
