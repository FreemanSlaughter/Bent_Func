"""Integer incidence inequalities for G and H at 576. See nine576gh.md."""
import sys
import check_phase576 as pg
from check_phase576 import Tv,wh,rank,sq,np,ct,Path,combinations,product
from check_nine576i import small,Counter
def dat(i):
 d,M,Z,G,r=Tv(i)
 x=np.arange(1<<d);T=r[x]
 return d,T,Z
def cuts(i):
 d,T,Z=dat(i);H=wh(T)
 for b,h in small.spaces(3,len(T)):
  if wh(H[h]).min()>0:continue
  U=[i for i in range(len(T)) if all(not(i&j).bit_count()%2 for j in b)]
  cs=list(small.cosets(U,len(T)))
  zs=[g for g in cs if not any(T[g])]
  basis=[]
  for i in U:
   if i not in small.span(basis):basis.append(i)
  assert len(basis)==d-3
  for z in zs:yield tuple(basis)+tuple(1<<k for k in range(d,11)),[g[0]for g in cs],z
import check_nine576i as big
def setup(i):
 global d,T,Z,groups,U,D,TX
 d,T,Z=dat(i)
 a=list(cuts(i))
 U=np.array([x for x,y,z in a]);D=np.array([y for x,y,z in a])
 X=np.array([np.bincount(c,minlength=len(T))for x,b,c in a])
 g=np.arange(len(T));inc=np.array([(((np.bitwise_count(g&a)%2)==u)&((np.bitwise_count(g&b)%2)==v))*1 for a,b,u,v in Z])
 pairs=inc@X.T//(1<<(d-5))
 groups=[np.flatnonzero(np.all(pairs.T==s,axis=1)) for s in [(2,1),(1,2),(2,2),(1,1),(4,1),(1,4)]]
 TX=np.concatenate([inc,X],axis=0)[:,T==0]
 assert Z==[(1,2,0,0),(4,16,0,0)]
 for l,co in zip(groups,[(20,14,36,24),(20,36,14,24),(4,9,9,18),(50,25,25,16)]):
  assert np.all(TX[l+2].sum(0)<=np.array(co)[2*TX[0]+TX[1]])
 big.Z0=D[:,:,None]
 big.Z1=U[:,None,:]^big.Z0
 big.Z2=(U[:,None,big.I]^U[:,None,big.J])^big.Z0
def word(k,g,v):
 t=np.arange(2048)
 q=T[t%len(T)].copy()
 for j,(a,c)in enumerate(zip(big.I,big.J)):
  if g>>j&1:q^=t>>a&t>>c&1
 for j,u in enumerate(v):q^=(np.bitwise_count(t&u).astype(int)&(t>>(d+2*k+j))&1)
 for j in range(k):q^=t>>(d+2*j)&t>>(d+2*j+1)&1
 return q

import json
def lines(name):
 short=set(tuple(map(int,line.split())) for line in (pg.folder/(name+'.short')).read_text().splitlines())
 for args in pg.data(name):
  f,t,k,g,v=args
  if (k,g,*v) in short:yield args
# A list of nonnegative integer multipliers for each comparison.
certificates=iter(json.loads(Path(__file__).with_name('nine576gh.json').read_text()))
def verify_lp(b,Y,ok):
 N=10**6
 assert Y.shape[0]==TX.shape[0]<5000 and Y.min()>=0 and Y.max()<1000
 for terms in next(certificates):
  co=np.zeros(len(TX),np.int64)
  for j,v in terms:
   assert type(v)==int and 0<v<10**10 and 0<=j<len(co) and co[j]==0
   co[j]=v
  # A fiber of inactive points contains at most 2**(11-d) ones.
  lower=co@Y-2**(11-d)*np.maximum(0,co@TX-N).sum()
  ok &= lower<=N*b
 return ok
def lp(i,args):
 f,t,k,g,v=args
 a,b,c,m,X=pg.test(i,args)
 h=np.sum(9**small.ranks(big.pols(word(k,g,v))),axis=1)
 z=np.searchsorted(big.C,c//3,side='right')-1
 S1,S2,S3=[big.bs(h[g])[z] for g in groups[:3]]
 hi=big.bfloor(h)[z]
 l=np.maximum(0,np.maximum(m.sum(0)-b,(S3-9*b+8)//9))
 ok=(S1+S2+2*l<=50*b)&(S1+12*l<=36*b)&(S2+12*l<=36*b)&(hi<=b)
 if i==6:
  S4=big.bs(h[groups[3]])[z]
  ok &= S4+17*np.maximum(m.sum(0),2*l)<=50*b
 if not ok.any():return None
 Y=np.vstack([m,np.array([big.floorI(int(x))[z]for x in h])])

 if not ok.any():return None
 tests=ok.copy()
 if not verify_lp(b,Y,ok).any():return None
 assert f==((4,1024),)
 hits=[len(set(small.span(v))&labels)for labels in [{1,2,3},{4,16,20}]]
 assert k==0
 if 4 in t[0]+t[1]:
  assert i==7
  j=next(j for j in range(2)if t[j]==(4,)*4 and hits[j])
  q=word(k,g,v)
  if j:q=q[swap]
  G=list(map(sq,big.pol9(q)))
  assert all(big.rk(x^y,1)==9 for x,y in combinations(G,2))
  assert not verify_lp(b,Y,tests&(c>616)).any()
  return 1
 assert t==((3,)*4,)*2 and max(hits)>0
 if 2*k+len(v)<11-d:
  assert not verify_lp(b,Y,tests&(b>12)).any()
  return 0
 assert i==7 and sorted(hits)==[1,3]
 region=(b<=46)|((b>=86)&(b<=110)&(c<=648))|((b>=129)&(b<=142)&(c<=520))
 assert not verify_lp(b,Y,tests&~region).any()
 Y[:2]=np.maximum(56,Y[:2])
 assert not verify_lp(b,Y,tests&(c>=648)&(b>=86)).any()
 Y[:2]=np.maximum(64,Y[:2])
 assert not verify_lp(b,Y,tests&(c>=624)&(b>=86)).any()
 q=word(k,g,v)
 for j,p in enumerate([q,q[swap]]):
  G=list(map(sq,big.pol9(p)))
  if hits[j]==1:
   assert all(big.rk(x^y,1)==8 for x,y in combinations(G,2))
  else:
   assert all(big.rk(x^y,1)>=7 for x,y in combinations(G,2))
   assert any(all(big.rk(G[u]^G[w],1)==9 and big.rk(G[u]^G[w],2)>=22 for u,w in combinations(range(4),2) if ((u^w)&sel).bit_count()%2)for sel in [1,2,3])
 return 2
t=np.arange(2048)
swap=t^(((t>>2)^t)&1)*5^(((t>>4)^(t>>1))&1)*18
def run():
 pg.lib=ct.CDLL(sys.argv[1])
 pg.folder=Path(sys.argv[2])
 for i,name in [(6,'G'),(7,'H')]:
  setup(i)
  cnt=Counter()
  for args in lines(name):
   ans=lp(i,args)
   cnt[ans]+=1
   if ans is not None:print(name,args[2:],ans,flush=True)
  print(name,cnt,flush=True)
  assert [sum(cnt.values()),cnt[0],cnt[1],cnt[2]]==([636,9,0,0] if i==6 else [5401,48,45,18])
def stationary():
 R=[0,64,96,112,120]
 for e in range(5):
  for r in product(range(5),repeat=4):
   if sum(r)<2:continue
   d=[min(r[0]+r[i],r[1]+r[5-i]) for i in (2,3)]
   def cost(t):return max(0,80-128//2**max(0,t))
   y1=16+sum(cost(3-e-x)for x in d)
   y2=sum(cost(3-min(e+x,z))for x,z in zip(d,d[::-1]))
   beta=min(y1,y2)
   full=sum(max(32,R[x])for x in r)
   if e==0:assert 32+beta+full>302
   bill=3*full
   if 0 in r:bill=min(bill,3*(sum(max(48,R[x])for x in r)-48)+32)
   assert max(64,R[e])+beta>110 or bill>648
   assert bill>520
if __name__=='__main__':
 stationary();run()
 assert next(certificates,None) is None
