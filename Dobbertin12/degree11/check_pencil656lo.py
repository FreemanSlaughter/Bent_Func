"""Classify the cubics of weight 656 with a zero nine-flat and minimum 192. See pencil656lo.md."""
import numpy as np
from collections import Counter
from itertools import combinations,product
from check_planes448 import wh
from check_r10pairs import rank
W=656
X=np.arange(2048)
def triples():
 """Weight triples of three nonzero quadratic-or-lower words on nine bits with polar sum zero."""
 # weight -> possible half-ranks of the polar
 hr={256:[0,1,2,3,4],512:[0]}
 for h in range(1,5):
  hr[256-(256>>h)]=[h];hr[256+(256>>h)]=[h]
 assert sorted(hr)==[128,192,224,240,256,272,288,320,384,512]
 out=[]
 for a,b,c in product(sorted(hr),repeat=3):
  if not a<=b<=c or a+b+c!=W:continue
  ok=[r for r in product(hr[a],hr[b],hr[c]) if r[0]<=r[1]+r[2] and r[1]<=r[0]+r[2] and r[2]<=r[0]+r[1]
      and not (0 in r and sorted(r)[1]!=sorted(r)[2])]
  if ok:out.append(((a,b,c),ok))
 return out
def mk(names,expr):
 v={s:1<<k for k,s in enumerate(names)}
 return [sum(v[ch] for ch in mon) for mon in expr]
# Coordinates from the low bit: z,u,a,b,c,d,e,f,g,h,i.
models={'V1':(10,mk('zuabcdefghi',['zab','zcd','uef','ugh','zu'])),
        'V2':(11,mk('zuabcdefghi',['zab','zcd','uae','ufg','uhi'])),
        'V3':(10,mk('zuabcdefghi',['zab','zcd','uae','ubf','ugh'])),
        'V4':(10,mk('zuabcdefghi',['zab','zcd','uac','uef','ugh']))}
def word(M):
 return sum(((X&m)==m).astype(int) for m in M)%2
def invariants(f):
 H=wh(1-2*f)
 A=wh(H.astype(np.int64)**2)//2048
 return tuple(sorted(Counter(abs(H).tolist()).items())),tuple(sorted(Counter(A.tolist()).items()))
def sections(f):
 H=wh(1-2*f);w=int(f.sum())
 w0=(1024-(H[0]+H[1:])//2)//2
 return np.concatenate([w0,w-w0])
def zero_flats(f):
 """All nine-flats a.x=s, b.x=t on which f vanishes, with a<b<a^b."""
 H=wh(1-2*f);Z=[]
 for a in range(1,2048):
  b=np.arange(a+1,2048);b=b[(a^b)>b]
  for A,B in product((1,-1),repeat=2):
   for y in b[H[0]+A*H[a]+B*H[b]+A*B*H[a^b]==2048]:Z.append((a,int(y),int(A<0),int(B<0)))
 return sorted(Z)
def rows(Q,d=9):
 return [sum(i^q for q in Q if q&i) for i in (1<<j for j in range(d))]
def span(S):
 v={0}
 for a in S:v|={x^a for x in v}
 return v
def inverse_on(Q,S):
 """Restriction to the covectors S of the inverse form on the image of Q."""
 M=rows(Q);pre={}
 for v in range(512):
  img=0
  for j in range(9):
   if v>>j&1:img^=M[j]
  pre.setdefault(img,v)
 # the inverse pairs Q(v,.) and Q(w,.) to Q(v,w)
 def val(x,y):
  v,w=pre[x],pre[y]
  return sum(((v>>(q&-q).bit_length()-1)&(w>>(q.bit_length()-1))&1)^((w>>(q&-q).bit_length()-1)&(v>>(q.bit_length()-1))&1) for q in Q)&1
 return [[val(x,y) for y in S] for x in S]
def q9(Q):
 x=np.arange(512)
 return sum(((x&m)==m).astype(int) for m in Q)%2
def tword(p,q,target):
 """The word with prescribed label weights and polars P,Q,P+Q, unique up to label translations."""
 a,b=q9(p),q9(q);c=a^b
 w=[a,b,c];x=np.arange(512)
 for k in range(3):
  # Add an affine word. Words with one polar and one weight other than 256 are translates.
  for l in range(1024):
   g=w[k]^(np.bitwise_count(x&(l>>1))&1)^(l&1)
   if g.sum()==target[k]:break
  w[k]=g
  assert w[k].sum()==target[k]
 lab=X&3
 f=np.zeros(2048,int)
 for k in range(3):f[lab==k+1]=w[k]
 return f
def alt(axes):
 terms=[i|j for i,j in combinations(axes,2)]
 for m in range(1<<len(terms)):yield [t for h,t in enumerate(terms) if m>>h&1]
def exhaust(keys):
 """All polar pairs after the reductions of pencil656lo.md, with their invariants."""
 P=[3,12]
 count=Counter()
 # Rank four and four: disjoint images, fresh axes e,f,g,h.
 for Q in alt([16,32,64,128]):
  if rank(rows(Q))!=4:continue
  assert rank(rows(set(P)^set(Q)))==8
  assert invariants(tword(P,Q,(192,192,272)))==keys['V1']
  count['V1']+=1
 # Rank four and six.
 for name,S in (('a',[1]),('ab',[1,2]),('ac',[1,4])):
  axes=S+[16,32,64,128,256][:6-len(S)]
  for Q in alt(axes):
   if rank(rows(Q))!=6:continue
   r=rank(rows(set(P)^set(Q)))
   ip=inverse_on(P,S);iq=inverse_on(Q,S)
   np_,nq=int(len(S)==2 and ip[0][1]),int(len(S)==2 and iq[0][1])
   # rank eight exactly when the common space is a line, or a plane on which one inverse is nonsingular
   assert (r==8)==(len(S)==1 or np_+nq==1)
   if r!=8:continue
   cls='V2' if len(S)==1 else 'V3' if np_ else 'V4'
   assert invariants(tword(P,Q,(192,224,240)))==keys[cls]
   count[cls]+=1
 return dict(count)
def polar(g):
 """Polar of a nine-bit word of degree at most two, as a list of coordinate pairs."""
 return [(1<<i)|(1<<j) for i,j in combinations(range(9),2) if int(g[0])^int(g[1<<i])^int(g[1<<j])^int(g[(1<<i)|(1<<j)])]
def image(Q):
 return span(rows(Q))
def classify(f):
 """Class of a word with zero nine-flat z=u=0, from the intrinsic data of the proof."""
 lab=X&3
 g=[f[lab==k] for k in (1,2,3)]
 pol=[polar(w) for w in g]
 wt=[int(w.sum()) for w in g]
 rk_=[rank(rows(q)) for q in pol]
 order=sorted(range(3),key=lambda k:(rk_[k],wt[k]))
 key=tuple((wt[k],rk_[k]) for k in order)
 if key==((192,4),(192,4),(272,8)):return 'V1'
 assert key==((192,4),(224,6),(240,8))
 P,Q=pol[order[0]],pol[order[1]]
 S=sorted(image(P)&image(Q))[1:]
 if len(S)==1:return 'V2'
 assert len(S)==3
 S=S[:2]
 a,b=inverse_on(P,S)[0][1],inverse_on(Q,S)[0][1]
 assert a+b==1
 return 'V3' if a else 'V4'
def sample(keys,need=25,limit=60000):
 """Random cubics vanishing on z=u=0 with light label z(ab+cd). Those of weight 656 and minimum 192 lie in the four classes."""
 rng=np.random.default_rng(656192)
 x=X>>2;z=X&1;u=X>>1&1
 par=lambda m:np.bitwise_count(x&int(m)).astype(int)&1
 P=q9([3,12])[x]
 hits=Counter();tried=0
 while min(hits.get(c,0) for c in keys)<need:
  tried+=1
  assert tried<=limit
  k=int(rng.integers(2,5))
  L=rng.integers(1,512,(k,2))
  G=sum(par(a)*par(b) for a,b in L)%2
  lin=0
  for a in L.ravel():
   if rng.integers(0,2):lin^=int(a)
  G=G^par(lin)^int(rng.integers(0,2))
  A=par(rng.integers(0,512))^int(rng.integers(0,2))
  f=(z*P)^(u*G)^(z*u*A)
  if f.sum()!=W:continue
  assert sections(f).min()==192
  c=classify(f)
  assert invariants(f)==keys[c]
  hits[c]+=1
 return tried,dict(sorted(hits.items()))
if __name__=='__main__':
 T=triples()
 for t,r in T:print('weights',t,'half-ranks',r)
 assert [t for t,r in T if t[0] in (128,192)]==[(128,240,288),(128,256,272),(192,192,272),(192,224,240)]
 keys={}
 for name,(d,M) in models.items():
  f=word(M)
  assert f.sum()==W
  s=sections(f)
  assert s.min()==192 and s.max()==W-192 and max(abs(wh(1-2*f)[1:]))==2*W-4*192
  Z=zero_flats(f)
  assert Z==[(1,2,0,0)]
  lab=X&3
  tr=tuple(int(f[lab==k].sum()) for k in range(4))
  keys[name]=invariants(f)
  print(name,'weight',int(f.sum()),'minimum section',int(s.min()),'zero nine-flats',len(Z),'label weights',tr)
 assert len(set(keys.values()))==3 and keys['V3']==keys['V4']
 # V3 and V4 have a unique zero nine-flat, so the two inverse restrictions are intrinsic.
 a,c,b=1,4,2
 assert inverse_on([3,12],[a,b])[0][1]==1 and inverse_on([1|16,2|32,64|128],[a,b])[0][1]==0
 assert inverse_on([3,12],[a,c])[0][1]==0 and inverse_on([1|4,16|32,64|128],[a,c])[0][1]==1
 print('V3 and V4 separated by the inverse forms on the common plane')
 for name,(d,M) in models.items():assert classify(word(M))==name
 print('Exhaustive polar pairs by class',exhaust(keys))
 tried,hits=sample(keys)
 print('Random words with a zero nine-flat and a label ab+cd:',tried,'tried, weight 656 and minimum 192 in',hits)
