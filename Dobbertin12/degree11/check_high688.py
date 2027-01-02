"""Minimum 288 at weight 688. Run verify_class688.sh with NumPy 2."""
from collections import Counter
from functools import cache, reduce
from itertools import product
from pathlib import Path
import operator
import subprocess
import numpy as np
from check_high672 import pair, rows, net_rank, forms, anf, par, wh, H

def generate688():
 a,b,c,d,e,f,g,h=[1<<i for i in range(8)]
 for r,(A,B,t) in enumerate([
   (pair(a,b)^pair(c,d),pair(a,b)^pair(e,f),6),
   (pair(a,c)^pair(b,d),pair(a,e)^pair(b,f),6),
   (pair(a,b)^pair(c,d),pair(a,c)^pair(b,e),5),
   (pair(a,b)^pair(c,d),pair(a,c)^pair(b,d)^pair(c,d),4)]):
    assert net_rank(A)==net_rank(B)==net_rank(A^B)==4
    for l in range(3):
        n=t+l; cnt=0
        if not 6<=n<=8:continue
        for S in H.spaces(t,4-l):
            V=S+tuple(1<<j for j in range(t,n))
            for C in forms(V):
                if not all(net_rank(v^C)==4 for v in [A,B]):continue
                if net_rank(A^B^C)!=6:continue
                yield r,n,[0,A,B,A^B,C,C^A,C^B,C^A^B]
                cnt+=1
        print('generated',r,n,cnt,flush=True)
@cache
def net_choices(q,n):
 X=np.arange(1<<n)
 w=np.zeros_like(X)
 for i,a in enumerate(rows(q)):
    w^=(X>>i&1)&H.par(X&(a&((1<<i)-1)))
 h=H.wh(1-2*w)
 out={}
 for i in np.flatnonzero(h):
    out[int(i)]=(w^H.par(i&X)^int(h[i]<0),np.sign(h[i])*h[X^i]//(1<<(n-3)))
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
 ok=abs(mat.astype(np.int16)@y[:,:,1:]).max(axis=(1,2))<=7
 for z in np.flatnonzero(ok):
    yield np.concatenate([np.zeros(1<<n,int)]+[a[0]for a in xs]+[A[r][t][0]for r,t in enumerate(out[z],5)])

def classify(program, name, words):
 count=0
 with open(name+'.in','w') as f:
    for t in words:
        assert 2048*int(t.sum()) == 688*len(t)
        print(len(t).bit_length()-1,*anf(t),file=f)
        count+=1
 with open(name+'.in') as f, open(name+'.models','w') as out:
    subprocess.run([program],stdin=f,stdout=out,stderr=subprocess.PIPE,check=True)
 lines=Path(name+'.models').read_text().splitlines()
 print(name,'candidates',count,'classes',len(lines),flush=True)
 for i,s in enumerate(lines):
    print(name,i,s)
 return lines

@cache
def group(t,A,B):
 mats=[]
 id=[1<<j for j in range(8)]
 for j in range(1,1<<t):
    for k in range(1,1<<t):
        if (j&k).bit_count()%2==0:
            g=[x^(k if x&j else 0) for x in id]
            if move(A,g)==A and move(B,g)==B:mats.append(g)
 for a,b,c,d in product(range(t),repeat=4):
    if a==b or c==d or a==c or a==d or b==c:continue
    g=id[:]
    g[a]^=1<<b;g[c]^=1<<d
    if move(A,g)==A and move(B,g)==B:mats.append(g)
 return sorted(set(map(tuple,mats)))
def fast():
 seen=set()
 totals=Counter()
 for r,n,Q in generate688():
    _,A,B,_,C,*_=Q
    if (r,n,C) in seen:continue
    t=[6,6,5,4][r]
    delta=[C];seen.add((r,n,C))
    for z in delta:
        for g in group(t,A,B):
            y=move(z,g)
            if (r,n,y) not in seen:
                seen.add((r,n,y));delta.append(y)
    totals[r,n]+=1
    yield from words(n,Q)
 print('orbits',sorted(totals.items()))
@cache
def wedge(x,y):
 return pair(x,y)
def move(q,g):
 s=0
 for i,a in enumerate(rows(q)):
    a&=(1<<i)-1
    while a:
        s^=wedge(g[i],g[(a&-a).bit_length()-1])
        a&=a-1
 return s
def models112():
 X=np.arange(64)
 A=((X&7)==0).astype(int)^((X>>3)==0)
 B=A^par(X&(X>>3))^1
 U=np.r_[A,B]
 w=abs(wh(1-2*U))
 assert set(np.flatnonzero(w==0))=={64+8*i+j for i in range(8)for j in range(8)if (i&j).bit_count()%2}
 X1=np.arange(128)
 I=np.arange(128)[:,None]
 sign=(1-2*(I>>6))
 for m in range(512):
    Q=sum(par(X&(m>>(3*j)&7))*(X>>(3+j)&1)for j in range(3))%2
    f=sign*wh(1-2*(A^Q))[(I&63)^X]
    g=sign*wh(1-2*(B^Q))[(I&63)^X]
    for L in [0,73,-73]:
        u=1 if L>=0 else -1
        k=abs(L)&63
        a=f[:,0]+u*f[:,k] if L else f[:,0]
        b=g[:,0]-u*g[:,k] if L else g[:,0]
        i,j=np.where(a[:,None]+b[None,:]==56)
        if not len(i):continue
        F=np.c_[f[i]+g[j],f[i]-g[j]]
        V=u*F[:,X1^abs(L)] if L else 0
        ok=(abs(F+V)[:,1:]+2*w[1:]).max(axis=1)<=56
        if L:ok&=abs(F-V).max(axis=1)<=56
        for t in np.flatnonzero(ok):
            W=np.r_[A^Q^par(i[t]&X)^(i[t]>>6),B^Q^par(j[t]&X)^(j[t]>>6)]
            if L:yield np.r_[U,U,W,W^par(73&X1)^int(L<0)]
            else:yield np.r_[U,U,U,U,W,W,W,W^1]

if __name__=='__main__':
    assert __debug__
    a=classify('./equiv','net',fast())
    b=classify('./equiv','inner',models112())
    result=subprocess.run(['./equiv'],input='\n'.join(a+b)+'\n',text=True,
                          capture_output=True,check=True)
    assert len(a)==12 and len(b)==4
    assert result.stdout==Path(__file__).with_name('high688_models.txt').read_text()
    assert len(result.stdout.splitlines())==13
    print('joint classes',len(result.stdout.splitlines()))
