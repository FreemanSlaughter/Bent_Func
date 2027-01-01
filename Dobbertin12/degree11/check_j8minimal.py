"""Exact verification for the minimum X correction at w=560, V=0."""
import json
from pathlib import Path
from itertools import product, combinations_with_replacement
import numpy as np
from j8base import *
from check_bal548 import anf

X=1-Z
U=t['DPX']
u0=(1-2*M)*u
v0=(1-2*M)*v
base=rows+[(P,184),(tv,0)]
for sg in [1,-1]:
    base.append((sg*(6-16*P)*v0,51200))
    base.append((sg*(1-2*P)*u0,18112))
assert np.abs(wh((6-16*b)*(1-2*L))).sum()==51200
assert np.abs(wh((1-2*b)*d)).sum()==18112

def eq(a,n):
    return [(a,n),(-a,-n)]

def branch(j):
    return eq(X*(pi^(P*(U^j))),4)+eq(pi*(1-P),0)

def pairs():
    for i in range(0,10,2):
        for j in range(i,10,2):
            for h in range(max(0,i+j-9),i+1):
                if i+j-2*h>=j:
                    yield (1<<i)-1, ((1<<j)-1)<<(i-h)

def models():
    yield np.repeat([1,0,0,0],256)
    for i,j in pairs():
        if j==0: continue
        g=np.bitwise_count(e&i).astype(int)&1
        h=np.bitwise_count(e&j).astype(int)&1
        word=2*g+h
        if i:
            for ys in combinations_with_replacement(range(4),4):
                yield (word==np.array(ys)[y]).astype(int)
        for p,q in ([(1,2),(1,3),(2,3)] if i else [(1,1)]):
            a=np.bitwise_count(word&p).astype(int)&1
            a1=np.bitwise_count(word&q).astype(int)&1
            for l,r in product(range(2),repeat=2):
                yield (y==0)*(a^l)^(y==1)*(a1^r)

def groups():
    out={}
    for uword in models():
        d0=b^uword
        pi0=(e==0)^(b*uword)
        cat=d0+2*pi0+4*b
        sig=tuple(map(int,np.bincount(cat,minlength=8)))
        out.setdefault(sig,[]).append(cat)
    return out

state_x=np.array([X*(D+2*pi+4*P==i) for i in range(8)])
def fixclass(sig):
    return list(zip(state_x,sig))

def xcut(ch,param,cat):
    assert ch in ('u','v') and len(param)==9
    h=np.array(param[:-1])
    a=param[-1] if ch=='u' else 0
    sign=d if ch=='u' else 1-2*L
    g=u0 if ch=='u' else v0
    bound=int(np.maximum(abs(wh(sign*h[cat])),32*a).sum())
    return ((h@state_x)*g+a*c,bound)

def sq8(z):
    idx=np.flatnonzero(anf(z)*(k[:256]==2))
    v=np.zeros_like(z)
    for i in idx:
        for j in idx:
            if i<j and i&j==0:
                v^=(e[:256]&(i|j))==(i|j)
    return v

def identity():
    # Simultaneous coordinate permutations reduce pairs of masks to four counts.
    for a in range(9):
        for b0 in range(9):
            for h in range(max(0,a+b0-8),min(a,b0)+1):
                shift=(1<<a)-1
                slope=((1<<b0)-1)<<(a-h)
                phi=np.bitwise_count(e&slope).astype(int)&1
                p=b[x^shift]
                m=phi^L
                for j in (0,1):
                    q=L[x^shift]^Q^phi^j
                    z=B^p^(q*m)
                    e0=((G-1+4*B)//8)%2
                    w=e0^((B^q)*z)^((1^q)*(p^(m*(z^B))))
                    for label in (0,3):
                        sl=(y==label)
                        assert not anf(z[sl])[k[:256]>2].any()
                        target=w[sl]^sq8(z[sl])^(e[sl]==shift)
                        assert not anf(target)[k[:256]>3].any()

def puncture():
    red={}
    def reduce(z):
        for m in sorted(red,reverse=True):
            if (z>>m)&1: z^=red[m]
        return z
    col=[sum(1<<i for i in range(256) if i.bit_count()<=3 and (j&i)==i) for j in range(256)]
    for i in range(256):
        if b[i]:
            z=reduce(col[i])
            if z: red[z.bit_length()-1]=z
    rem=[reduce(col[i]) for i in range(256) if not b[i]]
    assert len(red)==45 and 0 not in rem and len(set(rem))==210

    from itertools import combinations
    from collections import Counter
    for dim,maximum in [(1,30),(3,16)]:
        best=0
        for labels in combinations_with_replacement(range(1<<dim),9):
            xor=0
            span={0}
            for h in labels:
                xor^=h
                span.update([i^h for i in span])
            if xor or len(span)<1<<dim: continue
            counts=Counter([0,*labels]+[i^j for i,j in combinations(labels,2)])
            best=max(best,max(counts.values()))
        assert best==maximum

def check(rr,obj,limit,data,cat=None):
    tests,weights=data
    r=base+rr
    for ch,param in tests:
        assert all(type(i)==int and abs(i)<=10000000 for i in param) and param[-1]>=0
        r.append(cut(ch,param) if ch in ('c','l') else xcut(ch,param,cat))
    bound=verify((r,obj,Z,[1024,1024]),weights)
    assert bound<limit*weights[0]
    return bound//weights[0]

if __name__=='__main__':
    identity()
    puncture()
    cert=json.loads(Path(__file__).with_name('j8minimal.json').read_text())
    print('Off P',check([],pi*(1-P),12,cert[0]))
    zero=X*0
    check(branch(1),zero,0,cert[1])
    print('Upper and negative lower bounds on wt U',check(branch(0),U,316,cert[2]),check(branch(0),-U,-227,cert[3]))
    g=groups()
    assert len(g)==len(cert)-4==24 and sum(map(len,g.values()))==628
    n=0
    for sig,data in zip(sorted(g),cert[4:]):
        if len(data)==1:
            check(fixclass(sig),zero,0,data[0],g[sig][0])
            if len(g[sig])>1: assert all(ch in ('c','l') for ch,_ in data[0][0])
            if any(ch in ('u','v') for ch,_ in data[0][0]):n+=1
        else:
            assert len(g[sig])==len(data)
            for cat,rec in zip(g[sig],data):
                check(fixclass(sig),zero,0,rec,cat)
                n+=1
    print('628 records, 24 histograms, additional Fourier tests',n)
