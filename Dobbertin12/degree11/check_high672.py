"""Classify all cubic residue models with minimum section at least 256.
Run bash verify_class672.sh. Output (essential dimension, ANF monomial masks).
"""
import subprocess
import sys
from pathlib import Path
from functools import reduce
import operator
import check_nine648 as cut
from itertools import product
from collections import Counter,defaultdict
from functools import cache
import numpy as np
import check_high640 as H
from check_high640 import wh,rank,aff,anf,par,span,gl,spaces

def multisets(n):
 # two lists of columns after the a,b,c,... block of n columns
 for l in range({0:5,2:4,3:3,4:3}[n]):
    seen=set()
    for R in spaces(6,l):
        if R in seen:continue
        for g in gl:
            seen.add(tuple(greedy([int(g[r&7]+8*g[r>>3]) for r in R])))
        yield [r&7 for r in R],[r>>3 for r in R]
def greedy(S):
 b=[]
 for i in span(S):
    if i not in span(b):b.append(i)
 return b
def restricted(v,w,n):
 sub=[g for g in gl if all(g[b]==b for b in v+w)]
 done=set()
 for z in product(range(8),repeat=n):
    if z not in done:
        for g in sub:done.add(tuple(map(int,g[list(z)])))
        yield list(z)

def polars():
 P=(128,128,64)
 for v,w in multisets(0):
    if 1<=rank(v)<=2 and 1<=rank(w)<=2 and rank([a^b for a,b in zip(v,w)])==3:
        yield 'A0',[],[],v,w,P
 for v,w in multisets(2):
    if rank(v)!=1 or rank(w) not in (1,2):continue
    for q in restricted(v,w,2):
        a=[0,0]+v;b=q+w
        r=rank([i^j for i,j in zip(a,b)])
        if rank(w)==1 and r==3:yield 'A1',[(0,1)],[(0,1)],a,b,P
        if r in (1,2):yield 'A2',[(0,1)],[(0,1)],a,b,(128,64,128)
 for v,w in multisets(3):
    if max(rank(v),rank(w))>1:continue
    for i,j,k in restricted(v,w,3):
        if rank(v+[i])!=1 or rank(w+[j])!=1:continue
        if rank([i^j^k]+[x^y for x,y in zip(v,w)])<=2:
            yield 'A3',[(0,1)],[(0,2)],[0,0,i]+v,[0,j,k]+w,P
 for v,w in multisets(4):
    if max(rank(v),rank(w))>1 or rank([x^y for x,y in zip(v,w)])!=1:continue
    for i,j,k,l in restricted(v,w,4):
        if rank(v+[i,j])==rank(w+[k,l])==1:
            yield 'A4',[(0,1)],[(2,3)],[0,0,i,j]+v,[k,l,0,0]+w,P
 P=(96,128,96)
 A=[(0,1),(2,3)]
 for z in restricted([],[],4):
    if rank(z) in (1,2):yield 'B0',A,[],[0]*4,z,P
    if rank([z[1],z[3]])==1:yield 'B1',A,[(0,2)],[0]*4,z,P
    # a*e. Shift e to clear a. The columns of b and e agree on account of b+e.
    if rank(z[:3])==1 and z[3]==z[0]:yield 'B2',A,[(0,4)],[0]*5,[0]+z,P
 # A2, with zero residual coupling for the 64 section.
 for v,w in multisets(2):
    if rank(v)!=1 or rank(w)!=0:continue
    for q in restricted(v,w,2):
        a=[0,0]+v;b=q+w
        if rank([i^j for i,j in zip(a,b)]) in (1,2):
            yield 'A2z',[(0,1)],[(0,1)],a,b,(128,64,128)
def columns(a,p):
 N=1<<(3+len(a))
 t=np.arange(N);x=t&7;y=t>>3
 q=np.zeros_like(x)
 for i,j in p:q^=(y>>i)&(y>>j)&1
 for i,r in enumerate(a):q^=par(x&r)&(y>>i)
 return q
def choices(q,h):
 N=len(q);d=N.bit_length()-1
 t=np.arange(N)
 W=wh(1-2*q)
 seen=set()
 for i in np.flatnonzero(abs(W)==h*N//512):
    if i in seen:continue
    w=q^aff(d)[i]^int(W[i]<0)
    # translates in y change the Walsh shift by the polar row
    for j in range(0,N,8):
        a=q^q[t^j]
        seen.add(int(i)^sum(int(a[1<<s]^a[0])<<s for s in range(d)))
    yield w,wh(1-2*w)[1:]
def core(t):
 h=wh(1-2*t); b=[]
 for i in np.flatnonzero(h):
    if i not in span(b):b.append(int(i))
 if len(b)==len(t).bit_length()-1:return t
 u=sum(par(i&np.arange(len(t)))<<j for j,i in enumerate(b))
 a=np.zeros(1<<len(b),int)
 a[u]=t
 assert np.array_equal(t,a[u])
 return a
def models():
 stats=defaultdict(Counter)
 out={}
 for name,p,q,a,b,P in polars():
    S=stats[name];S['polars']+=1
    r=columns(a,p);s=columns(b,q);N=len(r)
    z=(np.arange(N)%8==0).astype(int)
    W=wh(1-2*z)[1:]
    V=[list(choices(z^f,target))for f,target in zip([r,s,r^s],P)]
    for (u,A),(v,B),(w,C1) in product(*V):
        S['tested']+=1
        if (abs(A+B)+abs(W+C1)).max()>320*N//512 or (abs(A-B)+abs(W-C1)).max()>320*N//512:continue
        S['passed']+=1
        t=core(np.concatenate([z,u,v,w]))
        assert 2048*t.sum()==672*len(t)
        assert abs(wh(1-2*t)[1:]).max()*2048==320*len(t)
        out.setdefault(t.tobytes(),t)
 for k,s in stats.items():print(k,s,flush=True)
 print('raw',len(out),flush=True)
 return out.values()
def inners():
 X=np.arange(64)
 A=((X&7)==0).astype(int)^((X>>3)==0)
 B=A^par(X&(X>>3))^1
 U=np.r_[A,B]
 w=wh(1-2*U)
 assert Counter(abs(w)) == {56:1,16:36,8:63,0:28}
 axes=np.arange(64)
 out=[]
 for m in range(512):
    Q=sum(par(X&(m>>(3*j)&7))*(X>>(3+j)&1)for j in range(3))%2
    f=wh(1-2*(A^Q));g=wh(1-2*(B^Q))
    for s in [12,20]:
        for i in np.flatnonzero(abs(f)==s):
            h=f[i^axes]*np.sign(f[i])
            for j in np.flatnonzero(abs(g)==32-s):
                k=g[j^axes]*np.sign(g[j])
                if (abs(h[1:]+k[1:])+abs(w[1:64])).max()>24:continue
                if (abs(h-k)+abs(w[64:])).max()>24:continue
                t=np.r_[U,A^Q^par(i&X)^int(f[i]<0),B^Q^par(j&X)^int(g[j]<0)]
                assert sum(t)==84 and abs(wh(1-2*t)[1:]).max()==24
                out.append(t)
 print('inner raw',len(out),flush=True)
 return out

from itertools import combinations
def pair(x,y):
 return sum(1<<(8*i) for i in range(8)if x>>i&1)*y ^ sum(1<<(8*i)for i in range(8)if y>>i&1)*x
def rows(q):
 return [q>>(i*8)&255 for i in range(8)]
def net_rank(q):
 return H.rank(rows(q))
def forms(B):
 for h in forms4:
    q=0
    for i,j in h:q^=pair(B[i],B[j])
    yield q
def make4():
 for m in range(64):
    h=[(i,j)for k,(i,j) in enumerate(combinations(range(4),2)) if m>>k&1]
    if net_rank(sum(pair(1<<i,1<<j)for i,j in h))==4:yield h
forms4=list(make4())
def generate():
 a,b,c,d,e,f,g,h=[1<<i for i in range(8)]
 # normal forms for A,B,A+B of rank four
 for r,(A,B,t) in enumerate([
   (pair(a,b)^pair(c,d),pair(a,b)^pair(e,f),6),
   (pair(a,c)^pair(b,d),pair(a,e)^pair(b,f),6),
   (pair(a,b)^pair(c,d),pair(a,c)^pair(b,e),5),
   (pair(a,b)^pair(c,d),pair(a,c)^pair(b,d)^pair(c,d),4)]):
    assert net_rank(A)==net_rank(B)==net_rank(A^B)==4
    for l in range(3):
        n=t+l; cnt=0
        for S in H.spaces(t,4-l):
            V=S+tuple(1<<j for j in range(t,n))
            for C in forms(V):
                if not all(net_rank(v^C)==4 for v in [A,B,A^B]):continue
                if t<6 and any(H.rank(rows(v)+rows(w^C))>t for v in [A,B,A^B]for w in [0,A,B,A^B]):continue
                yield r,n,[0,A,B,A^B,C,C^A,C^B,C^A^B]
                cnt+=1
        print('generated',r,n,cnt,flush=True)
def valid(Q):
 c=Counter();t=Counter()
 for i,f in enumerate(Q[1:],1):
    for v in H.span(Hbasis(f))[1:]:
        c[v]+=1;t[v]^=i
 return not any(n==6 or n==4 and t[v] for v,n in c.items())
@cache
def Hbasis(f):
 z=[]
 for i in rows(f):
    if i not in H.span(z):z.append(i)
 return tuple(z)
@cache
def net_choices(q,n):
 X=np.arange(1<<n)
 w=np.zeros_like(X)
 for i,a in enumerate(rows(q)):
    w^=(X>>i&1)&H.par(X&(a&((1<<i)-1)))
 h=H.wh(1-2*w)
 out={}
 for i in np.flatnonzero(h):
    out[int(i)]=(w^H.par(i&X)^int(h[i]<0),np.sign(h[i])*h[X^i]//(1<<(n-2)))
 return out
def words(n,Q):
 A=[(0,0)]+[net_choices(q,n) for q in Q[1:]]
 f=[next(iter(a)) for a in A[1:5]]
 k=reduce(operator.xor,f)
 xs=[A[i][v]for i,v in enumerate(f,1)]
 out=[]
 for i in A[5]:
    for j in A[6]:
        if (k^i^j) in A[7]:out.append((i,j,k^i^j))
 if not out:return
 y=np.array([[a[1] for a in xs]+[A[r][t][1]for r,t in enumerate(v,5)]for v in out],dtype=np.int16)
 mat=1-2*H.par(np.arange(8)[:,None]&np.arange(1,8)[None,:])
 ok=abs(mat.astype(np.int16)@y[:,:,1:]).max(axis=(1,2))<=3
 for z in np.flatnonzero(ok):
    yield np.concatenate([np.zeros(1<<n,int)]+[a[0]for a in xs]+[A[r][t][0]for r,t in enumerate(out[z],5)])

def generate_words():
 for r,n,Q in generate():
    if valid(Q):
        yield from words(n,Q)

def classify(program, name, words):
 count=0
 with open(name+'.in','w') as f:
    for t in words:
        assert 2048*int(t.sum()) == 672*len(t)
        print(len(t).bit_length()-1,*anf(t),file=f)
        count+=1
 with open(name+'.in') as f, open(name+'.models','w') as out:
    subprocess.run([program],stdin=f,stdout=out,stderr=subprocess.PIPE,check=True)
 lines=Path(name+'.models').read_text().splitlines()
 print(name,'candidates',count,'classes',len(lines),flush=True)
 for i,s in enumerate(lines):
    print(name,i,s)
 return lines

def borderline():
 X=np.arange(256)
 A=((X&7)==0).astype(int)^((X&56)==0)
 p=X>>6&1;q=X>>7
 U=np.r_[A,A^p*q];v=abs(wh(1-2*U))
 assert U.sum()==148 and v[256]==72
 assert v[1:].max()<=80
 out=[]
 for a in range(64):
    for b in range(64):
        f=par(a&X);g=par(b&X)
        paired=A^(p^f)*(q^g)
        free=paired^p*q
        C=wh(1-2*free)
        for j in np.flatnonzero(abs(C)==64):
            W=free^par(j&X)^int(C[j]<0)
            for w in [np.r_[W,paired],np.r_[paired,W]]:
                t=np.r_[U,w]
                if abs(wh(1-2*t)[1:]).max()>80:continue
                assert sum(t)==336
                out.append(t)
 print('edge raw',len(out),flush=True)
 return out

from itertools import permutations
def verify_pairs():
    # Exhaust the common-support case for the first two alternating forms.
    full=list(forms((1,2,4,8)))
    assert len(full)==28
    target={(u,v)for u in full for v in full if net_rank(u^v)==4}
    seen=set()
    for a,b,c,d in permutations(range(1,16),4):
        if rank([a,b,c,d])<4:continue
        seen.add((pair(a,b)^pair(c,d),pair(a,c)^pair(b,d)^pair(c,d)))
    assert target==seen

def verify_sections():
    assert cut.third_cut(136,80,[],'')==[(56,'B')]
    assert sorted(cut.D9[64])==[(0,3,1),(1,0,2),(1,1,2),(1,2,2),(2,1,4)]
    assert sorted(cut.D9[96])==[(2,0,6)]
    assert sorted(cut.D9[128])==[(0,0,2),(0,1,2),(0,2,2),(1,1,4)]
    X=np.arange(64)
    A=((X&7)==0).astype(int)^((X&56)==0)
    # Translation test from check_664.py.
    pw=np.uint64(1)<<X.astype(np.uint64)
    tr={(pw*A[X^j].astype(np.uint64)).sum() for j in X}
    q=cut.quadratics(6)^(pw*A.astype(np.uint64)).sum()
    assert len(tr)==64 and set(q[np.bitwise_count(q)==14])==tr
    wa=abs(wh(1-2*A))
    keep=[]
    for r in range(4):
        D=par(X&(X>>3)&((1<<r)-1))
        for j in range(64):
            w=wh(1-2*(A^D^par(X&j)))
            if abs(w[0])==20 and (abs(w[1:])+wa[1:]).max()<=16:
                keep.append((r,j,int(w[0])))
    assert keep==[(3,0,-20)],keep

if __name__ == '__main__':
 assert __debug__
 types=cut.survivors(672)[0]
 assert types[4:] == [('boundary',256,64,[(192,192,224),(192,208,208)]),
      ('factor9',288,96),('triples9',288,112),('triples9',296,112),
      ('third',312,136),('third',320,144)]
 assert cut.fails(512,144,32)
 assert cut.third_cut(144,64,[],'')==[(56,'B'),(64,'?')]
 assert sorted(cut.T9[144])==[(1,0,36)]
 verify_sections()
 verify_pairs()
 assert not borderline()
 for name,fn in [('boundary',models),('inner',inners),('net',generate_words)]:
    if len(sys.argv)>2 and name not in sys.argv[2:]:continue
    classify(sys.argv[1],name,fn())
 if len(sys.argv)==2:
    old=Path(__file__).with_name('class672_checks.txt').read_text().splitlines()
    for name,count in [('boundary',30),('inner',1),('net',4)]:
        rows=[' '.join(x.split()[2:]) for x in old if x.startswith(name+' ') and x.split()[1].isdigit() and x.split()[2].isdigit()]
        assert len(rows)==count
        assert rows==Path(name+'.models').read_text().splitlines()
    data=Path('net.models').read_text().strip().splitlines()
    a=Path('inner.models').read_text()
    for i,x in enumerate(data):
        lines=subprocess.check_output([sys.argv[1]],text=True,input=a+x+'\n',stderr=subprocess.PIPE).splitlines()
        assert len(lines)==(1 if i==3 else 2)
    print('inner 0 equals net 3')
