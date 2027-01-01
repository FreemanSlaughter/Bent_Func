from collections import Counter
from itertools import combinations,product
import numpy as np
from check_flat548 import walsh
from check_r10pairs import rank
x=np.arange(256)
k=np.bitwise_count(x).astype(int)
y=x+256*(k%2)
B8=np.minimum(np.bitwise_count(y),10-np.bitwise_count(y))<=2
low=[n for n in range(256)if n.bit_count()<=3]
def col(h):return sum(1<<i for i,m in enumerate(low)if h&m==m)
basis={}
def reduce8(h):
 for pivot,b in basis.items():
  if h>>pivot&1:h^=b
 return h
def lift():
 u=sum(1<<n for n in range(256)if B8[n])
 null=[]
 for n in range(256):
  if not B8[n]:continue
  a=reduce8(col(n)^(1<<(n+93)))
  z=a&((1<<93)-1)
  if z:basis[(z&-z).bit_length()-1]=a
  else:null.append(a>>93)
 assert null==[u]
def rep(h):return (h&255)^(-((h>>9)&1)&255)
def lowsets():
 lift()
 G=[z for z in range(1024)if z.bit_count()==4]
 assert len(G)==210 and {rep(i)for i in G}==set(x[~B8])
 H={i:reduce8(col(rep(i)))for i in G}
 R={i:H[i]&((1<<93)-1)for i in G}
 assert len(set(R.values()))==210 and min(R.values())>0
 p=15
 base={j:next(q for q in G if (p&q).bit_count()==j)for j in range(4)}
 targets={R[p]^R[q]:q for q in base.values()}
 db={0:()}
 for a in G:
  assert R[a] not in db
  db[R[a]]=(a,)
 for a,b in combinations(G,2):
  t=R[a]^R[b]
  assert t not in db
  db[t]=(a,b)
 def sums():
  for a,b in db.items():yield a,b
  for a,b,c in combinations(G,3):yield R[a]^R[b]^R[c],(a,b,c)
 raw={q:set()for q in base.values()}
 for s,w in sums():
  for t,q in targets.items():
   if s^t not in db:continue
   u=(p,q)+w+db[s^t]
   if len(set(u))==len(u):raw[q].add(tuple(sorted(u)))
 def perm(s,t):
  pos=lambda z,i:tuple(j for j in range(10)if (z>>j&1)+2*((z>>j+10)&1)==i)
  f=dict(it for j in range(4)for it in zip(pos(s,j),pos(t,j)))
  return lambda a:sum(1<<f[j] for j in range(10)if a>>j&1)
 temp=set()
 for z in G:
  if z==p:continue
  q=base[(z&p).bit_count()]
  f=perm(q+(p<<10),z+(p<<10))
  for a in raw[q]:temp.add(tuple(sorted(f(i)for i in a)))
 assert len(temp)==80
 answer={0}
 for z in G:
  f=perm(p,z)
  for a in temp:
   h=0
   for i in a:
    j=f(i)
    h^=H[j]^(1<<(93+rep(j)))
   assert h&((1<<93)-1)==0
   answer.add(h>>93)
 assert len(answer)==2473
 return np.array([[h>>j&1 for j in range(256)]for h in answer],int)
a=np.arange(1024)
wt=np.bitwise_count(a).astype(int)
d=2*((wt+1)//2)-5
Q=((wt+1)//2-1)%2
B=1^((wt&3)==3)*1^((wt&4)!=0)*1
L=(a&1)&(1^(a>>1)^(a>>2))
labels=[np.flatnonzero(((a&1)==i)&(((a>>1^a>>2)&1)==j))for i,j in product(range(2),repeat=2)]
W=[B[l]for l in labels]
E=(k<=1)&(x%2==0)
def cap():
 for T,M,A in product(range(2),repeat=3):
  R=T^M
  for X,Y in product(range(-18,19),repeat=2):
   if (X-2*T-4*A)%8 or (Y-2*T-4*(A^M))%8:continue
   D=((Y-X-4*M)//8)%2
   K=A^M^D^(M*R)
   assert X*X+Y*Y<=512+136*T-256*(X==0 or Y==0)-112*(1-T)*M-192*K*(1-R)
 assert np.all((d-(1-2*Q)-4*B)%8==0)
 template=np.r_[d,d-4*L]
 assert Counter(abs(walsh(template)))=={0:2032,1024:16}
 assert np.array_equal(np.flatnonzero(template==-7),1024+labels[2][E])
 for h in set(template):
  for n in range(-17,18,2):
   if (n-h)%8:continue
   assert (n-h)**2<=256-192*((n-h)//8%2)+512*(h==-7)
 assert 192*528-56*(256+496)-256-192*66+12288==192*305+64
def sharp():
 x1,x2,x3,x4,x5=[(a>>i)&1 for i in range(5)]
 h=(1^x2^x3)*(((1^x2^x4)*(1^x2^x5))^(x1*(x2^x4^x5)))
 assert h.sum()==192 and (h*(1-L)).sum()==64
 assert ((h^(L*(wt<=2)))*(1-(B^L))).sum()==40
def off():
 f=np.array([walsh(h)for h in W])
 assert [w.sum()for w in W]==[60,32,80,60]
 # All direction triples in greedy echelon form.
 n=np.array([i for i in combinations(range(1,256),3) if i[0]^i[1]>i[1] and all(i[2]^j>i[2] for j in [i[0],i[1],i[0]^i[1]])])
 assert len(n)==97155
 c=np.arange(8)
 v=np.bitwise_xor.reduce(n[:,None,:]*((c[:,None]>>np.arange(3))&1)[None,:,:],axis=2)
 d8=f[:,v]@(1-2*(np.bitwise_count((c[:,None]&c)).astype(int)&1))//8
 assert d8[[0,1,3]].max(2).sum(0).max()==48
 # Six-flats and their error Gram matrices.
 r=np.array([np.ones(256,int)]+[(x>>i)&1 for i in range(8)])
 def check(h):
  g=(r*h)@r.T%2
  assert rank((g@(1<<np.arange(9))).tolist())==8
 check(E)
 count=0
 for i in range(1,256):
  for j in x[(x>i)&((x^i)>x)]:
   u,v,w=f[:,i],f[:,j],f[:,i^j]
   if ((f[:,0]+abs(u)+abs(v)+abs(w))[[0,1,3]]//4).max()<25:continue
   for b,c in product([1,-1],repeat=2):
    y=((f[:,0]+b*u+c*v+b*c*w)//4)[[0,1,3]]
    if y.max()<25:continue
    assert y.max()==32
    h=(((np.bitwise_count(x&i)&1)==int(b==-1))&((np.bitwise_count(x&j)&1)==int(c==-1))).astype(int)
    check(E^(h*W[2]))
    count+=1
 assert count==56
def slices():
 u=(a>>1&255)^(-(a>>9)&255)
 v=((a&1)|(a>>2&254))^255
 I,J,K,L3=labels
 p=B8.astype(int)
 assert np.array_equal(p[u[I]],W[0]) and np.array_equal(p[u[J]],W[1])
 assert np.array_equal(p[v[J]],W[1]) and np.array_equal(p[v[L3]],W[3])
 assert len(set(u[np.r_[I,J]]))==len(set(v[np.r_[J,L3]]))==256
 U=lowsets()
 U=np.concatenate([U,U^p])
 P=U[:,u[I]];Q1=U[:,u[J]];R=U[:,v[J]];S=U[:,v[L3]]
 D={}
 for j,r in enumerate(R):D.setdefault(r.tobytes(),[]).append(j)
 counts=Counter()
 for i,r in enumerate(Q1):
  for j in D.get(r.tobytes(),[]):
   b,c,d=P[i],Q1[i],S[j]
   n=int(b.sum()+c.sum()+d.sum())
   e=int((b*(1-W[0])).sum()+(c*(1-W[1])).sum()+(d*(1-W[3])).sum())
   if n<=152 and e<=15:
    counts[n,e]+=1
    if e==0:
     if n:
      assert n==152 and all(np.array_equal(z,W[l])for z,l in zip([b,c,d],[0,1,3]))
     continue
    yield n,e,b^c^d
 print('Matched triples:',dict(sorted(counts.items())))
 assert counts=={(0,0):1,(152,0):1,(32,14):560,(148,14):560,(32,10):112,(140,10):112,(56,14):16,(124,14):16}
def batch(v):
 k=1
 v=np.ascontiguousarray(v)
 while k<256:
  t=v.reshape(-1,2,k)
  a=t[:,0].copy()
  t[:,0]+=t[:,1]
  t[:,1]=a-t[:,1]
  k*=2

 return v
def slopes():
 p=np.arange(512)
 Q8=(np.bitwise_count(p[:,None]&x).astype(int)&1)^(p[:,None]>>8)
 Z=Q8*W[2]^E
 order=np.random.default_rng(30).permutation(np.arange(1,256))
 for n,e,h in slices():
  t=(Z if n<=88 else Z[:1])^h
  for j in order:
   spectrum=batch(1-2*(t^t[:,x^j]))
   assert np.array_equal(spectrum[0],walsh(1-2*(t[0]^t[0,x^j])))
   good=np.max(abs(spectrum),1)>=256-4*(39-2*e)
   if not good.any():break
   t=t[good]
  else:raise AssertionError("Unresolved triple")
 def top(h):
  z=h.copy()
  for j in range(8):z[(x>>j&1)==1]^=z[(x>>j&1)==0]
  return k[z!=0].max()
 assert top(W[2])==4 and top(W[0]^W[1]^W[3])==4
 def gap(I):
  for j in range(1,256):
   if np.array_equal(I,I[x^j]):
    f=I*(1-2*(W[2]^W[2][x^j]))
    yield (I.sum()-abs(walsh(f)).max())//4
 assert max(gap(np.ones(256,int)))>=56
 bound=Counter()
 for j in p:
  if j%256==0:continue
  X=Q8[j]
  assert any(t>=16 for t in gap(X))
  b=(Z[j]^Q8*X).sum(1)
  if b.min()<40:
   bound[int(b.min())]+=1
   if b.min()==8:
    assert j==257 and np.array_equal(np.flatnonzero(b==8),[0,1])
 print('Minimum costs through 39:',bound)
 assert bound=={8:1,24:16,36:128}
if __name__=='__main__':
 cap()
 sharp()
 off()
 slopes()
