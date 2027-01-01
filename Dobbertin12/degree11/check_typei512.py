"""Read the covering records of check_typei512.cpp from standard input."""
import sys
from functools import cache
from collections import defaultdict, Counter
from itertools import combinations
import numpy as np
from check_planes448 import Avals, bits, possible, zero, table
from check_r10pairs import sq, rank

def read():
 shapes=defaultdict(list)
 sizes=[]
 for line in sys.stdin:
  if line.startswith('#'):
   sizes.append(int(line.split()[-1]))
   continue
  p,s,h=line.split(':');h=h.strip()
  f=tuple(tuple(map(int,x.split('.'))) for x in s.split())
  ranks=tuple(''.join(sorted(h[i:i+4])) for i in range(0,len(h),4))
  sig=(ranks[0],tuple(sorted([tuple(sorted(ranks[1:7])),tuple(sorted(ranks[7:13]))])))
  shapes[f,sig].append(line.strip())
 assert sizes==[50624,38192,16368,16384,42496,50624,16384]
 print('Cover and spectrum filter',sum(sizes),sum(map(len,shapes.values())),len(shapes))
 return shapes
@cache
def cap(f):
 vals=np.array([j for j,t in f for _ in range(t)][::-1]+[0]*2048)
 hs=np.cumsum(vals)
 d=np.arange(226,600,2)[:,None]
 v=hs[1023+d[:,0]//2]//2-64-2*d[:,0]
 assert np.all(np.diff(v)<=0) and v[-1]<0 and v[0]<570
 return v
@cache
def bd(f):
 v=cap(f)
 t=np.arange(190)[:,None]*3+np.arange(81)*2
 return ((226+2*(np.searchsorted(-v,-t,side='right')-1)-225)*4)//3
@cache
def tab(g):
 return table(tuple(map(int,g)))
def filt(f,h):
 t=tab(h[0]);s=[sum(tab(g) for g in rr) for rr in h[1]]
 b=np.maximum.reduce([t]+[tab(g) for rr in h[1] for g in rr])
 b=np.maximum(b,(np.maximum(*s)*3+np.minimum(*s)+11)//12)
 x,z=np.where((b<=bd(f))&(np.arange(190)[:,None]>=24))
 return x*2,z,b[x,z],bd(f)[x,z]

@cache
def strong(g):
 assert g.count('2')<=1 and set(g)<=set('234')
 K=np.full((190,81),999)
 for a in Avals():
  r=list(map(int,g))
  for h in set([-1]+r):
   if h!=-1 and not possible(h,a,0):continue
   rr=r[:]
   if h!=-1:rr.remove(h)
   u=np.full(190,999);u[0]=0 if h==-1 else zero(h,0)
   for i in rr:
    v=np.full(190,999)
    for d in Avals()[1:]:
     if h!=-1 and (i!=3 or h!=3) and d<48:continue
     if possible(i,a,d):
      x=d//2;v[x:]=np.minimum(v[x:],u[:190-x]+zero(i,d))
    u=v
   K=np.where((u[:,None]<=np.arange(81))&(K>a),a,K)
 return K

@cache
def cost(central=False):
 z=np.full((190,190),999)
 for a in [a for a in Avals() if a<=124]:
  w=[x for x in Avals() if possible(4,a,x)]
  for p,x in enumerate(w):
   if 4*x>378:break
   for y in w[p:]:
    if y*3+x>378:break
    if x==0 and y<48:continue
    for i,r in enumerate(w):
     if r<y or r<(60 if not x and not central else 48) or 2*r+y+x>378:continue
     for q in w[i:]:
      if not x and q<60:continue
      c=x+y+r+q
      if c>378:break
      k=sum(zero(4,d) for d in (x,y,r,q))
      z[c//2,k]=min(z[c//2,k],a)
 return np.minimum.accumulate(z[:,:81],axis=1)

def tight(g):return cost() if g=="4444" else strong(g)
def mid(f,h):
 t=cost(True) if h[0]=='4444' else tight(h[0]);s=[sum(tight(g) for g in rr) for rr in h[1]]
 b=np.maximum.reduce([t]+[tight(g) for rr in h[1] for g in rr])
 b=np.maximum(b,(np.maximum(*s)*3+np.minimum(*s)+11)//12)
 x,z=np.where((b<=bd(f))&(np.arange(190)[:,None]>=24))
 return x*2,z,b[x,z],bd(f)[x,z]

def fget(line):
 k,l,g,*v=map(int,line.split(':')[0].split())
 f={13,50,67}
 j=0
 for i in range(7):
  for t in range(i):
   if g>>j&1:f.add(1<<t|1<<i)
   j+=1
 for a in range(k):f.add(3<<(7+2*a))
 for a,m in enumerate(v):
  for y in bits(m):f.add(y|(1<<(7+2*k+a)))
 return f
def masks():
 yield 1,2
 for i in [1,2]:
  for j in [1,2,3]:
   for b in [0,1]:yield i,(j<<(4 if i==1 else 2))|b*(3-i)
def reduce(f,v):
 a=v&-v
 h=set()
 for x in f:
  if a&x:
   for b in bits(v^a):
    if not x&b:h^={(x^a)|b}
  else:h^={x}
 return h
def four(f,m):
 i,j=m
 # pivot avoid u or z
 b=1<<((j&~3)&-(j&~3)).bit_length()-1 if j>3 else j
 pw=bits(2047-i-b)
 res=[]
 for y in [0,i,b,i|b]:
  h=set()
  for x in f:
   if x&i and not y&i:continue
   terms=[0] if not x&b else (bits(j^b)+([0] if y&b else []))
   for t in terms:
    w=((x&~(i|b))|t)
    if w.bit_count()==2:h^={w}
  res.append(h)
 return pw,res
def gr(X,pw):
 return tuple(rank([sum(1<<(x|y) for y in X if not x&y) for x in basis]) for basis in [pw,[x|y for x,y in combinations(pw,2)]])

def twist(f,m):
 i,j=m
 # common radical: solves all pairings vs W
 pw,g=four(f,m)
 b=(j&~3)&-(j&~3) if j>3 else 2
 def F(t):return sum((t&x)==x for x in f)%2
 w=[x| (b if ((x&j).bit_count()%2) else 0) for x in pw]
 cols=[]
 for a,r in enumerate(pw):
  vals=[(1<<(pw.index(x^r)+l*9)) for l,p in enumerate(g) for x in p if x&r]
  cols.append(sum(vals))
 dim=rank(cols)
 for t in (i,b,i|b):
  if rank([x|(F(t^a)^F(t)^F(a))<<36 for x,a in zip(cols,w)])!=dim:return True
 return False


def pairs(line):
 h=line.split(':')[-1].strip()
 g=[''.join(sorted(h[j:j+4])) for j in range(4,52,4)]
 return tuple(sorted(tuple(sorted(tuple(sorted(x[t:t+2])) for t in (0,2,4))) for x in [g[:6],g[6:]]))

def finalbounds(f,h,rows):
 c,z,b,upper=mid(f,h)
 if not len(c):return []
 x=c//2
 patterns={pairs(line) for line in rows}
 res=[]
 for w in patterns:
  ss=[np.array([(tight(g)[x,z]+tight(t)[x,z]) for g,t in side]) for side in w]
  for a in Avals():
   if a>max(upper):break
   valid=(a>=(cost(True) if h[0]=='4444' else tight(h[0]))[x,z])
   if h[0]=='3333':
    valid &= ((a>=48)|(2*x>=192))&((a>0)|(2*x>=256))
   beta=[]
   for u in ss:
    req=np.maximum((u-a+1)//2,0)
    req=np.where(req>0,np.maximum(16,req),0)
    beta.append(np.maximum((sum(req)+1)//2,req.max(axis=0)))
   valid &= (a+sum(beta)<=upper)
   for j in np.flatnonzero(valid):
    if h[0]=="3333" and w[1]==(("3333","3333"),("4444","4444"),("4444","4444")) and 208<=c[j]<256:
     assert ss[1][0,j]<=a
    res.append((a,2*int(x[j]),int(upper[j]),int(beta[0][j]),int(beta[1][j])))
 return res


def rh(p,pw):
 return rank([sum(x^t for x in p if x&t) for t in pw])

def uniform(rows):
 sizes=Counter()
 for line in rows:
  f=fget(line)
  k,l,g,*v=map(int,line.split(':')[0].split())
  assert k==0 and v[:2]==[1,2]
  if l==4:
   left={4:8,8:4,12:8}[v[2]]
   right={16:32,32:16,48:32}[v[3]]
   assert {x for x in f if x<128 and x.bit_count()==2}=={left|right}
   assert line.split(':')[1].strip()=='2.1024'
  else:
   assert l==3 and line.split(':')[1].strip()=='2.1024'
  sizes[l]+=1
  pw,G=four(f,(1,2))
  assert rank([sum(x^t for x in p if x&t) for t in pw for p in G])==6
  assert all(twist(f,m) for m in masks())
 assert sizes=={3:45,4:9}
 print('Uniform rank six, by number of couplings',sorted(sizes.items()))

def mixed(rows,res):
 assert all(c<=156 and (c<=144 or u-a<16) for a,c,u,_,_ in res)
 for line in rows:
  f=fget(line)
  pw,G=four(f,(1,16))
  sqs=list(map(sq,G))
  cross=[[gr(sqs[i]^sqs[j],pw) for i in (0,2)] for j in (1,3)]
  assert all(r>=8 for row in cross for r,k in row)
  for col in [*cross,*zip(*cross)]:
   assert max(k for r,k in col)>20
  pw,G=four(f,(1,2))
  assert all(sq(p)!={60} for p in G if rh(p,pw)==4)
 print('Mixed central ranks',len(rows),'phases',len(res),'weight rows')

def asymmetric(rows,res):
 for a,c,u,_,bound in res:
  if c>=256:
   assert a<64 and (u-a-bound < 16 or (a==0 and u-a-bound<32))
   if a==0 and c>=280:
    assert 225+16+3*(c+bound)/4>480
   if a:assert c<280
  else:
   assert u-a-bound<16
   if c>=192:assert a<96
   if c>=208:
    assert u<a+bound+8
 for line in rows:
  f=fget(line)
  hs=line.split(':')[-1].strip()
  low=4 if hs[28:]=='3'*24 else 16
  hi=20-low
  assert hs[4:28]=='3'*24 or hs[28:]=='3'*24
  assert twist(f,(1,2))
  lowcuts=[m for m in list(masks())[1:] if m[1]&(low*3)]
  assert len(lowcuts)==6 and all(twist(f,m) for m in lowcuts)
  pw,G=four(f,(1,2))
  for n in [low,low*2,low*3]:
   assert all(rh(reduce(p,n),[t for t in pw if t!=n&-n])==4 for p in G)
  for n in [hi,hi*2,hi*3]:
   high=[j for j,m in enumerate(masks()) if m[1]&~3==n]
   if hs[4*high[0]:4*high[0]+4]!='3333':continue
   assert all(not reduce(reduce(reduce(p,n),low),low*2) for p in G)
 print('Asymmetric groups',len(rows),'phases',len(res),'weight rows')

def run():
 shapes=read()
 kept={k:v for k,v in shapes.items() if len(filt(*k)[0])}
 print('First section bounds',len(kept),sum(map(len,kept.values())))
 assert len(kept)==32
 sizes=[]
 for (f,h),rows in kept.items():
  if set(h[1][0]+h[1][1]+(h[0],))=={'3333'}:
   assert f==((2,1024),)
   uniform(rows)
   sizes.append(len(rows))
   continue
  res=finalbounds(f,h,rows)
  if not res:continue
  sizes.append(len(rows))
  if h[0]=='2333':
   assert set(h[1][0]+h[1][1])=={'3333'}
   mixed(rows,res)
  else:
   assert f==((2,1024),) and h[0]=='3333'
   assert {pairs(line) for line in rows}=={((('3333','3333'),)*3,(('3333','3333'),('4444','4444'),('4444','4444')))}
   asymmetric(rows,res)
 assert sorted(sizes)==[54,102,300]
if __name__=='__main__':run()
