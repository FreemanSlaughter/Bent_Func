"""Minimum hyperplane m>=288 and second minimum r>=112. See high712.md."""
from collections import Counter
from itertools import combinations_with_replacement
import numpy as np
import check_nine648 as cut
from check_high640 import wh, anf, par
from check_high680 import possible

if not __debug__:
    raise RuntimeError('Assertions required')


def cuts(weight):
    for kind,m,*tail in cut.survivors(weight)[0]:
        if m<288 or not possible(11,weight,m):
            continue
        r,=tail
        if r<112 or not possible(10,m,r):
            continue
        if kind!='third':
            assert kind=='triples9' and r==112
            yield m,r,0
        else:
            for t,c in cut.third_cut(r,2*m-4*r,[],''):
                if possible(9,r,t):
                    if t<64:
                        assert (t,c) in [(32,'A'),(48,'A'),(56,'B')]
                    yield m,r,t


def sums(S,total,cap):
    return sorted((v,total-v) for v in S if v>=total-v and 2*v-total<=cap
                  and total-v in S)


def test():
    triples=[(m,112,0) for m in (288,296,304,312)]
    third=[(312,136,56),(320,128,32),(320,136,56),(320,140,56),
           (320,144,56),(328,136,56),(328,140,56),(328,144,56),
           (328,152,64),(336,148,56),(336,152,64),(336,156,68)]
    assert list(cuts(712))==sorted(triples+third)
    print('cuts',sorted(triples+third))
    assert cut.rm36_weights()[10]==0
    # The mixed slope restricts the cubic to a product of a linear form and
    # a rank-four quadratic, with distance six from the quadratic code.
    x=np.arange(32)
    g=(x&1)&(((x>>1)&(x>>2))^((x>>3)&(x>>4)))
    mask=np.uint64(sum(int(b)<<i for i,b in enumerate(g)))
    assert np.bitwise_count(cut.quadratics(5)^mask).min()==6
    for m,r,u in triples:
        h=736-2*m
        total=1024-2*(712-m)
        bound=1424-4*m
        pairs=sums(cut.T9,total,bound-288+h)
        print('triples',m,h,sorted(cut.T9[h]),pairs)
        for y,z in pairs:
            assert y>0 and z>0
    for v in (48,64,80,96,112,128,144):
        print('nine-bit options',v,sorted(cut.T9[v]))
    eight=cut.sums_triples(2)
    assert sums(eight,136,8)==[(72,64)]
    assert eight[72]=={(1,0,36)}
    assert eight[64]=={(0,1,16),(0,2,16)}
    # Rank-one mixed coupling in the eight-bit comparison at m=336.
    x=np.arange(256)
    A=((x&7)==0).astype(int)^((x&56)==0)
    p=x>>6&1
    q=x>>7
    a=wh(1-2*A)
    b=wh(1-2*(A^p*q))
    F=A^((p^par(x&9))*q)
    c=wh(1-2*F)
    d=wh(1-2*(F^p*q))
    v=np.flatnonzero(abs(d)==64)
    assert len(v)==2
    peaks=[]
    for j in v:
        h=d[x^j]*np.sign(d[j])
        peaks.append(int(max((abs(a+b)+abs(c+h))[1:].max(),(abs(a-b)+abs(c-h)).max())))
    assert min(peaks)>80
    print('eight-bit final peaks',peaks)
    # Label comparison at (320,128,32).
    delta=cut.sums_delta(5)
    vals=[s for s in delta if abs(4*s-240)<=3*16]
    assert [z for z in combinations_with_replacement(sorted(vals),4)
            if sum(z)==240]==[(48,64,64,64)]
    assert delta[48]=={(2,0,6)}
    assert max(k for k,l,s in delta[64])==1


def enumerate296():
    X=np.arange(512)
    A=((X&7)==0).astype(int)^((X&56)==0)
    p=X>>6&1
    q=X>>7&1
    t=X>>8
    a=wh(1-2*A)
    b=wh(1-2*(A^(p*q)))
    seen=set()
    for two in (0,1):
        paired,other,free=(t,t,q) if two else (q,p,t)
        for l in ([0,1,9] if two else [1,9]):
            cnt=Counter()
            for f in (r+s for r in [0,1,2] for s in [0,8,16]):
                base=A^(p*paired)^(par(f&X)*other)^(par(l&X)*free)
                for m in range(512):
                    F=base.copy()
                    for j in range(3):
                        F^=(par(X & (m>>(3*j)&7))&(X>>(3+j)))&1
                    G=wh(1-2*(F^(p*q)))
                    h=wh(1-2*F)
                    kbits=np.arange(64)
                    if l:
                        kbits=np.r_[kbits,kbits+(128 if two else 256)]
                    possible_sums=[144,112,96] if two else [96,64]
                    for k in kbits[np.isin(abs(h[kbits]),possible_sums)]:
                        s=int(h[k])
                        if k>k^l:
                            continue
                        u=np.flatnonzero(abs(G)==192-abs(s))
                        if not len(u):
                            continue
                        cnt['test']+=len(u)
                        j=h[X^k]*np.sign(s)
                        z=G[X^u[:,None]]*np.sign(G[u])[:,None]
                        valid=(abs(a+b)+abs(z+j))[:,1:].max(1)<=240
                        valid&=(abs(a-b)+abs(z-j)).max(1)<=240
                        for w in u[valid]:
                            cnt['ok']+=1
                            T=F^par(k&X)^int(s<0)
                            L=F^(p*q)^par(int(w)&X)^int(G[w]<0)
                            V=np.r_[A,A^(p*q),T,L]
                            if V.tobytes() in seen:
                                continue
                            assert V.sum()==712 and abs(wh(1-2*V)[1:]).max()==240
                            seen.add(V.tobytes())
                            yield anf(V)
            print('two pairs',two,'slope',l,'tested',cnt['test'],'passed',cnt['ok'])
    print('raw records',len(seen))


if __name__=='__main__':
    test()
    with open('res','w') as out:
        for row in enumerate296():
            print(11,*row,file=out)
