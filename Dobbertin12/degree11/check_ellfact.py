"""Class filters for the rank-four weight-1280 factor with a rank-four quadratic.
Run beside check_elliptic4.py. All costs use units of 16, budget 5808."""
from itertools import product
from check_elliptic4 import word,xsum,linears,lower_bound,basis

counts = [[(6,)],[(2,4)],[(0,2,2,2),(1,1,1,3)],[(0,0,0,1,1,1,1,2)],[(0,)*10+(1,)*6]]
tags = '0ABCVDEG'
mon = [6,10,12,18,20,33,65]+[y+(1<<i) for y in [32,64] for i in range(1,5)]+[96]
weights={}
def data():
 for u in range(1<<16):
    s=u&127; l=u>>7
    poly=[7,25]+[m for i,m in enumerate(mon) if u>>i&1]
    f=xsum(word(m)for m in poly)
    W=[(f^t).bit_count() for t in linears]
    low=[min(b,128-b)for b in W]
    m=min(low);p=lower_bound(poly)
    if l:
        assert m>=40 and p>=4
        if l>=256 or ((l&15) and (l>>4) not in [0,l&15]):assert p>=6
        if m==40:
            col1,col2=l&15,(l>>4)&15
            assert l<256 and (not col1 or not col2 or col1==col2)
            assert low.count(40)==2
            assert len(basis([x^low.index(40)for x,v in enumerate(low)if v<=48]))<=3
        elif m<48:
            assert m==44 and p>=8
        if l==1:
            assert (m==40)==(s&~43==0)
            if m==40:assert not (low[0]==40 and low[1]==40) and all(low[i^1]!=40 for i,w in enumerate(low) if w==40)
        continue
    b=s&31
    tag='0' if not b else 'A' if b in [1,3,5,7,9,11,17,21,25,31] else 'C' if b&1 else 'B'
    # Divided squares of B and B+Q on z.
    q=((b>>1&1)*(b>>4&1))^((b>>2&1)*(b>>3&1))
    assert sorted([q,q^1^(b&1)])=={'0':[0,1],'A':[0,0],'B':[0,1],'C':[1,1]}[tag]
    if s>>5:tag=tags[tags.index(tag)+4]
    assert (m,p)=={'0':(24,4),'A':(32,0),'B':(40,4),'C':(48,0),'V':(32,4),'D':(48,0),'E':(48,4),'G':(56,0)}[tag]
    assert all(v%8==0 for v in W)
    if tag=='0': assert W[:2]==[24,40] and min(low[2:])==56
    if tag=='V': assert W[:2]==[32,32] and min(low[2:])==56
    if tag=='A': assert low.count(32)==1 and min(v for v in low if v!=32)==48 and low[low.index(32)^1]==64
    if tag=='B':
        opt=[i for i,w in enumerate(low)if w==40]
        assert len(opt)==4 and xsum(opt)==1
    if tag=='E':
        opt=[i for i,w in enumerate(low)if w==48]
        assert len(opt)==8 and len(basis([i^opt[0]for i in opt]))==3
        assert sum(W[i]>64 for i in opt)%2==0
        assert len({i>>5 for i in opt})==1
        assert len({(W[i]>64)^(W[i^1]>64)for i in opt})==1
    weights[s]=tag,m,p,W
def cost(s,a):
    tag,m,p,W=weights[s]
    if (tag in 'AD' and a) or (tag in 'CG' and not a):p=8
    j=m*7+48*(tag in '0V' and a)
    u=max(14*p,12*p+max(0,320-9*m))
    return j,u
def coarse():

 for a,d in product(range(2),range(5)):
  low=[cost(s,a)for s in range(1,128)]
  high=[(280,56)]
  zero=[cost(0,a)]
  r=16>>d
  for e,fj,ff in product(range(d+1),range(2),range(2)):
      # fj (ff) equals 1 iff lambda reaches zero on J (F).
      S=16>>e
      j=(16-S*fj)*280+fj*(S*224+r*(zero[0][0]-224))
      best=10**6
      for ns in counts[d]:
       fs=lambda n,L:min(u*n+v*(r-n)for u,v in L)
       for i in range(len(ns))if ff else [-1]:
        c=sum(fs(n,high) for k,n in enumerate(ns) if i!=k)
        if i>=0:
         c+=fs(ns[i],low+zero)
         c+=sum(sorted(fs(n,low)-fs(n,high)for k,n in enumerate(ns) if i!=k)[:S//r-1])
        best=min(best,c)
      if j+best<=5808:
        assert (e==1 and fj and ff) or (e==0 and (fj or (ff and d==4 and not a)))
        if e: assert 5808-j-best<7*44

def extras():
 for d in range(4):
    r=16>>d
    for ns in counts[d]:
        assert sum(min(7*n*b+(r-n)*max(56,592-9*b)for b in range(40,65,8))for n in ns)>=2800
 for label,target in [('VEEEDDDD',288),('0VVVADDD',240)]:
    v=[cost(next(i for i,w in weights.items() if w[0]==c),0)for c in label]
    def score(b,t):
        ns=[2*(i==b)+(((i^b)&t).bit_count()&1)for i in range(8)]
        return sum(n*j+(2-n)*a for n,(j,a) in zip(ns,v))
    assert min(score(b,t)for b in range(8)for t in range(1,8))==7*target
def spaces(n):
 if n==0:yield (0,);return
 for q in spaces(n-1):
  for b in range(q[-1]+1,128):
   if all((b^x)>=b for x in q):yield tuple(sorted(q+tuple(b^x for x in q)))
def names(L):
 return ''.join(sorted(weights[s][0]for s in L))
def analyze(d,mix,a):
 r=16>>d
 best={}
 c=[cost(s,a)for s in range(128)]
 if mix:c += [(280,56)]
 def jcost(L):return sum(c[s][0]for s in L)*r
 def fcost(L):
    base=sum(c[s][1]for s in L)*r
    u=sorted((c[s][0]-c[s][1]for s in L),reverse=True)
    return base+min(sum(n*v for n,v in zip(ns,u))for ns in counts[d])
 # In the mixed case, relax each of the two lambda-nonzero halves
 # to the uniform bounds m>=40 and active charge>=56.
 H=(128,)*(2**(d-1)) if mix else ()
 for q in spaces(d-int(mix)):
   ks=[b for b in range(128) if all((x^b)>=b for x in q)]
   for y in ks:
    J=tuple(v^y for v in q)
    j=jcost(J+H)
    # Every inactive cell costs >=168, at most r at this price.
    if j+6*224-min(6,r)*56>5808:continue
    for b in ks:
      F=tuple(s^b for s in J)
      v=5808-j-fcost(F+H)
      if v<0:continue
      key=(names(J),names(F))
      best[key]=max(v,best.get(key,0))
 if best:print('mixed' if mix else 'both zero',d,a, ' '.join('%s/%s:%d'%(j,f,v)for (j,f),v in sorted(best.items())),flush=True)
if __name__=='__main__':
 data();coarse();extras()
 print('All cell data and coarse filters verified.',flush=True)
 for mix in (True,False):
  for d,a in product(range(int(mix),5),range(2)):analyze(d,mix,a)
