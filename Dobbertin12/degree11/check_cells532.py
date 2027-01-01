"""Run on output of check_cells532.cpp. Exact verification with Python and NumPy."""
import sys, json, itertools
from pathlib import Path
import numpy as np
from functools import lru_cache
from check_bal10 import verify, definitions, wh
from check_bal532 import model

def read(fname):
 with open(fname) as stream:
  for l in stream:
   if l[0]!=" ":
    g=int(l.split()[0]);g=~g if "mixed" in l else g;d[g]=[]
   else:d[g].append(tuple(map(int,l.split())))
 assert all(len(o)==(512 if g>=0 else 1024) for g,o in d.items())
d={}
def choices(o,r,g):
 def floor(i,a,b):
  n=max(a,b-r,r-b+2)
  if r==0 and n<=15:
   n=max(n,min(17,int(error(g,i).sum())))
  return n
 return sorted((floor(i,a,b),i,h) for i,a,b,h in o)
def basics(t=0,k=0):
 st,y,rows,obj,grp,sz=model(t,6 if k==0 else 3,raw=True)
 e=y['e'];M=(e==3).astype(int)^(t*(e&1))
 g=1-2*(y['D']^M)
 y['gu']=g*y['u'];y['gv']=g*y['v']
 y['h']=y['D']*(1-grp)
 return y,rows
def generate():
 for g,o in d.items():
  if g<0:
   for r in (0,6):
    budget=28 if r else 44
    x,y=choices(o[:512],r,~g),choices(o[512:],r,~g^((1<<28)-1))
    def pairs(t,b):
     for i,u in enumerate(t):
      if 2*u[0]>b:break
      for v in t[i:]:
       if v[0]+u[0]>b:break
       yield u,v
    for a,b in pairs(x,budget-2*y[0][0]):
     for c,f in pairs(y,budget-a[0]-b[0]):
      P,I,H=zip(a,b,c,f)
      for k in [0,1]:
       if k and (r or sum(P)>22):continue
       yield ~g,r,k,I[:2]+tuple(u+512 for u in I[2:]),P,H
   continue
  for r in (0,6):
   tab=choices(o,r,g)
   def add(seq,n,lo,B):
    if n==0:yield tuple(seq);return
    for i in range(lo,len(tab)):
     if tab[i][0]*n>B:break
     yield from add(seq+[tab[i]],n-1,i,B-tab[i][0])
   for seq in add([],4,0,28 if r else 44):
    P,I,H=zip(*seq)
    for k in [0,1]:
     if k and (r or sum(P)>22):continue
     yield g,r,k,tuple(I),tuple(P),tuple(H)
def T8(g):
 i=np.arange(256)
 y=np.array([v.bit_count() for v in range(256)])
 F=(y<=2)|(y>=7)
 for a in range(8):
  for b in range(a):
   if g&1:F^=((i>>a&i>>b&1)>0)
   g>>=1
 return F.astype(int),y//2%2
def LP(r,k):
 y,rows=basics(0,k)
 if r: rows.append((-y['V']*(y['e']!=3),-48))
 m=(y['Z']==0).astype(int)
 for n in range(4):
  v=m*(y['e']==n)
  rows+= [(v*y['D'],0),(-v*y['D'],0),(-v*y['pi'],0)]
 rows.append((y['gv'],0))
 for a in range(0,13):
  rows.append((4*y['gu']+a*y['c'],0))
 rows+=[(m,1024),(-m,-1024),(y['Z'],1024),(-y['Z'],-1024)]
 A,b=zip(*rows)
 return np.array(A),np.array(b)
def allcases():
 for g,pack in itertools.groupby(generate(),key=lambda v:v[0]):
  ls=list(pack)
  ix=np.array([v[3] for v in ls])
  A,Q=T8(g)
  G,H=[wh(np.tile(1-2*u,4))[:256]//4 for u in (A,A^Q)]
  for st in range(0,len(ls),400):
   block=ix[st:st+400]
   a=np.arange(256)
   I=(block[:,:,None]^a)&255
   signs=1-2*(block[:,:,None]>>8&1)
   mixed=(block[:,:,None]>>9)>0
   def f(Y):
    a,b,c,d=Y.transpose(1,0,2)
    return abs(np.array([a+b+c+d,a+b-c-d,a-b+c-d,a-b-c+d]))
   W=f(np.where(mixed,H[I],G[I])*signs*np.array([1,1,1,-1])[None,:,None])
   Z=f(np.where(mixed,G[I],H[I])*signs)
   E=[W.sum(axis=(0,2))]+[np.maximum(Z*4,32*x).sum(axis=(0,2)) for x in range(13)]
   for v,F in zip(ls[st:st+400],zip(*E)):
    g,r,k,I,p,h=v
    z=[v for n,t in zip(p,h) for v in (t,-t,-n)]+list(F)
    yield v,z
@lru_cache(None)
def base():
 X=np.arange(256)
 Y=np.array([[(j&i).bit_count()%2 for i in X] for j in X])
 aug=X+256*Y[255]
 swaps=[]
 for i in range(10):
  for j in range(i):
   a=aug^(((aug>>i^aug>>j)&1)*((1<<i)+(1<<j)))
   perms=((a^((a>>9)*1023))&255)
   swaps.append((i,j,perms))
 return X,Y,aug,swaps
def words(g,I):
 X,Y,aug,swaps=base()
 A,Q=T8(g)
 Y1=Y[np.array(I)&255]
 D=A[None,:]^Y1^(np.array(I)[:,None]>>8&1)^((np.array(I)[:,None]>>9)*Q)
 return D
def error(g,j):
 A,Q=T8(0)
 K=A^words(g,[j])[0]
 X=np.arange(256)
 S=(X==0).astype(int)^((A^Q)&K)
 h=0
 for i in range(8):
  for l in range(i):
   if (g&1):
    p=(X>>i)&(X>>l)&1
    S^=p&h;h^=p
   g>>=1
 for r in range(3,-1,-1):
  for mask in range(256):
   if mask.bit_count()!=r:continue
   z=S
   for i in range(8):
    if mask>>i&1:z=z^z[X^(1<<i)]
   if z.sum()>128:S^=(X&mask)==mask
 return S

def prelim():
 y,R=basics()
 off=y['V']*(y['e']!=3)
 for m,b in [(48,29),(72,20),(120,4)]:
  yield (R+[(-off,-m)],y['pi'],y['Z'],[1024,1024]),b

def sieve(duals):
 tables={}
 for r,k in [(0,0),(6,0),(0,1)]:
  y,_=basics(0,k)
  A,b=LP(r,k)
  R=list(zip(A,b))
  t=[]
  for w in duals[str(r)+str(k)]:
   offset=verify((R,0*y['Z'],y['Z'],[1024,1024]),[1,w])
   coeff=[(i-len(b)+30,a) for i,a in w if len(b)-30<=i<len(b)-4]
   t.append((offset,coeff))
  tables[r,k]=t
 count=0;L=[]
 for v,z in allcases():
  count+=1
  if not any(off+sum(int(z[i])*a for i,a in c)<0 for off,c in tables[v[1:3]]):
   L.append(v)
 print('Four-section tuples',count,'after joint bounds',len(L))
 return L

def checks(it,certs):
 it=list(it)
 assert len(it)==len(certs)
 for (data,b),c in zip(it,certs):
  n=verify(data,c)
  assert n<b*c[0]
  print('Integer bound',n//c[0] if b else 'infeasible')

def lifts():
 B,r,d,E=definitions(464)
 for x in range(1024):
  e=x%4;y=(x>>2)^(255 if e in [1,2] else 0);k=y.bit_count()
  A=int(k<=2 or k>=7);L=int(e==3);Q=((k+1)//2)%2;gamma=1-2*Q;delta=int(k==0)
  d8=k+k%2-5
  assert gamma*(1-2*L)*r[x]*d[x]==-d8-2*L
  assert -2*gamma*d8==2-8*A+16*delta
  assert B[x]==A^(L*Q)
  assert E[x]==delta^(L*A*(1-Q))

def multiplicities():
 # H0=Q plus an arbitrary affine form on S. The restriction of q0
 # from definitions(464) is Q there.
 _,r,d0,_=definitions(464)
 x=np.arange(1024)
 S=(x%4==3)
 parity=np.array([i.bit_count()%2 for i in range(1024)])
 assert np.array_equal((r<0)[S],np.array([((i.bit_count()+1)//2)%2 for i in range(256)]))
 keys={}
 for j in range(512):
  h=S & ((r<0)^parity[(x>>2)&(j&255)]^(j>>8))
  key=tuple(int(np.sum(h*(r*d0==a))) for a in (1,-3,5))
  keys.setdefault(key,[]).append(j)
 assert len(keys)==10 and keys[36,84,0]==[0] and keys[126,1,9]==[256]
 return sorted(keys)

def refine(key,positive):
 y,rows=basics()
 Z=y['Z']
 h0=Z*y['P']
 G=y['G']
 S=(y['e']==3).astype(int)
 for a,b in zip((1,-3,5),key):
  v=h0*(G==a)
  rows+=[(v,b),(-v,-b)]
 for s in [1,-1]:
  rows.append((s*y['l']*G,6144))
  for a in ['c','l']:
   rows.append((s*(1-2*h0)*S*y[a],1024))
 if positive:rows.append((-y['V'],-64))
 else:rows.append((y['V'],0))
 return y,rows,Z,[1024,1024]

def refined_tests(short):
 for key in multiplicities():
  y,rows,g,sz=refine(key,True)
  h=y['h']
  p=y['pi']
  V=y['V']
  off=V*(y['e']!=3)
  yield (rows,p,g,sz),25
  yield (rows,22*p-h,g,sz),144
  for _,j,_,_,P,H in short:
   t=rows+[(-p,-sum(P)),(h,sum(H)),(-h,-sum(H))]
   if j:
    t.append((-off,-48))
    yield (t,V,g,sz),70
    yield (t,-off,g,sz),-52
   else:
    yield (t,V,g,sz),128
  if key!=(36,84,0):
   y,rows,g,sz=refine(key,False)
   yield (rows,y['pi'],g,sz),24
   yield (rows,22*y['pi']-y['h'],g,sz),43
   if key==(126,1,9):
    yield (rows,0*g,g,sz),0

def shortlists(L):
 assert len(L)==18990
 assert all(k==0 for _,j,k,I,p,h in L)
 assert sum(max(v[3])>=512 for v in L)==15078
 pos=[v for v in L if sum(v[-2])<=24 and 22*sum(v[-2])-sum(v[-1])<=143]
 zero=[v for v in L if sum(v[-2])<=23 and 22*sum(v[-2])-sum(v[-1])<=42]
 assert len(pos)==4 and len(zero)==2 and all(v[1]==0 for v in zero)
 assert all(len(set(v[3]))==1 for v in pos+zero)
 assert [(g,j,I[0],p[0],h[0]) for g,j,k,I,p,h in pos]==[
    (0,0,0,1,46),(26755104,6,256,5,94),
    (129987361,6,252,5,86),(262042400,0,252,3,74)]
 return pos

if __name__=='__main__':
 assert __debug__
 lifts()
 read(sys.argv[1])
 cert=json.loads(Path(__file__).with_name('cells532.json').read_text())
 checks(prelim(),cert['pre'])
 L=sieve(cert['dual'])
 short=shortlists(L)
 tests=list(refined_tests(short))
 assert len(tests)==len(cert['refined'])==99
 for (spec,b),c in zip(tests,cert['refined']):
  assert verify(spec,c)<b*c[0]
 print('532 refined bounds passed, remaining V=0, H0=Q')
 with open(sys.argv[1]+'.surv','w') as out:
  for v in L:
   print(repr(v),file=out)
