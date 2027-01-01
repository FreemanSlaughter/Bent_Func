"""Transverse derivative comparison for weight 688, ten-coordinate boundary models."""
from functools import cache
from itertools import combinations
from pathlib import Path
import subprocess
import sys

import numpy as np
from check_h10_688 import X,Q,pack,rank,labels,par,wh,volume,top,support,wedge_rank,odd_floor,dist

HERE=Path(__file__).resolve().parent
MODELS=(HERE/'boundary688_models.txt').read_text().splitlines()
ROWS=(HERE/'b688_remaining.txt').read_text().splitlines()
# Per model: b cap, phase rows, retained rank-four records, four-volume decompositions.
COUNTS={
    6:(56,152,1,0),
    7:(56,2362,4,0),
    8:(56,539,4,0),
    19:(60,444,54,1),
    20:(60,3082,16,0),
    22:(56,2601,1,0),
    23:(56,3160,1,0),
    27:(52,764,0,0),
    28:(58,1450,0,1),
    29:(58,2365,0,0),
}
X4=np.arange(16)
PAIRS=[(i,j) for i in range(4) for j in range(i)]


def prepare(i):
    d,*m=map(int,MODELS[i].split())
    assert d==10
    T=sum(((X&u)==u).astype(int) for u in m)%2
    assert T.sum()==344
    limit=COUNTS[i][0]
    assert limit<=62
    with open(f'fl{i}','w') as out:
        subprocess.run(['./flats'],input=' '.join(map(str,[d,len(m),*m]))+'\n',
                       stdout=out,check=True,text=True)
    with open(f'input{i}','w') as out:
        for v in range(1,1024):
            z=labels(v)
            A=top(T[z[0]])
            assert support(A)>=7 and wedge_rank(A)==9
            for j,y in enumerate(z):
                w=int(T[y].sum())
                assert w<=216
                if w<192+128-2*limit:continue
                h=wh(1-2*T[y])
                required=4*(512-2*(2*limit+w-192))
                if np.sort(abs(h))[-16:].sum()>=required:
                    print(1024*j+v,required,*h,file=out)
    with open(f'input{i}') as src,open(f'supports{i}','w') as out:
        subprocess.run(['./supports'],stdin=src,stdout=out,check=True)


def spectra():
    """Walsh signs for four-bit quadratics of weight six."""
    for j in range(64):
        q=sum((X4>>a&X4>>b&1) for t,(a,b) in enumerate(PAIRS) if j>>t&1)
        if not j:continue
        h=wh(1-2*(q%2))
        if max(abs(h))!=4:continue
        for a in range(16):yield j,h[X4^a]//int(h[a])


def factored(i,T,limit):
    J,H=zip(*spectra())
    assert len(J)==448
    H=np.array(H)
    rows=set()
    for line in Path(f'supports{i}').read_text().splitlines():
        idx,*r,_=map(int,line.split())
        z,n=divmod(idx,1024)
        y=labels(n)[z]
        F=wh(1-2*T[y])
        U=np.bitwise_xor.reduce([((X4>>j)&1)*m for j,m in enumerate(r)],axis=0)
        C=H@F[U]
        for w in np.flatnonzero(C>=4*(512-2*(2*limit+int(T[y].sum())-192))):
            cost=int((192-int(T[y].sum())+(512-C[w]//4)//2)//2)
            # Insert the bit eliminated by the label equation.
            lb=n&-n
            S=tuple((a&(lb-1))^((a&~(lb-1))<<1) for a in r)
            rows.add((cost,(n,*S),J[w]))
    return sorted(rows)


def solutions(V,z):
    """All coefficient masks giving z as a sum of columns of V."""
    P={}
    sol=[0]
    def reduce_bits(v,t):
        while v:
            j=v.bit_length()-1
            if j not in P:break
            a,b=P[j]
            v^=a
            t^=b
        return v,t
    for i,w in enumerate(V):
        a,b=reduce_bits(w,1<<i)
        if a:P[a.bit_length()-1]=a,b
        else:sol += [x^b for x in sol]
    a,b=reduce_bits(z,0)
    if not a:
        for x in sol:yield b^x


def directions(T):
    """Rank-two contractions and bases of their images."""
    A=top(T)
    D=[]
    for h in range(1,1024):
        rows=[]
        for j in (1<<k for k in range(10)):
            u=0
            for m in A:
                if m&j:
                    z=m^j
                    while z:
                        b=z&-z
                        if b&h:u^=m^j^b
                        z^=b
            rows.append(u)
        assert rank(rows)
        if rank(rows)==2:
            x,y=sorted(set(rows)-{0})[:2]
            D.append((h,x,y))
    return D


def decompositions(T):
    seen=set()
    for group in combinations(directions(T),4):
        H=[h for h,x,y in group]
        if rank(H)<4:continue
        f=sum(par(X&h)<<i for i,h in enumerate(H))
        if any(f[x] or f[y] for _,x,y in group):continue
        u=[int(np.flatnonzero(f==1<<i)[0]) for i in range(4)]
        Z=np.flatnonzero(f==0)
        v0=[(x,y,h) for h,(_,x,y) in zip(u,group)]
        a=pack(top(T^np.bitwise_xor.reduce([volume(v) for v in v0])))
        B=[]
        for _,x,y in group:
            W=[x,y]
            for t in Z:
                if rank(W+[int(t)])>len(W):W.append(int(t))
            assert len(W)==6
            B+=W[2:]
        M=[pack(top(volume((*v0[i//4][:2],t)))) for i,t in enumerate(B)]
        for m in solutions(M,a):
            V=[]
            for j,(x,y,z) in enumerate(v0):
                for k in range(4):
                    if m>>(4*j+k)&1:z^=B[4*j+k]
                V.append((x,y,z))
            key=tuple(sorted(pack(top(volume(v))) for v in V))
            if key not in seen:
                seen.add(key)
                yield V


def candidates(i,T,limit):
    out=factored(i,T,limit)
    assert len(out)==COUNTS[i][2]
    for row in Path(f'fl{i}').read_text().splitlines():
        a,b,c,j,m=map(int,row.split())
        if m<=limit:out.append((m,(a,b,c),0))
    D=list(decompositions(T))
    assert len(D)==COUNTS[i][3]
    for V in D:
        for j in (1,2,3):
            U=V[0]+V[j]
            if rank(U)==6:out.append((52,U,0))
    return sorted(out)


@cache
def options(v,V,j):
    z,w=labels(v)
    L=sum(par(X&a)<<k for k,a in enumerate(V))
    h=w[np.unique(L[w],return_index=True)[1]]
    if len(V)==5:
        P=np.zeros(1024,int)
        for k,(u,t) in enumerate(PAIRS):
            if j>>k&1:P^=volume((V[0],V[u+1],V[t+1]))
    else:
        P=volume(V[:3])^(volume(V[3:]) if len(V)==6 else 0)
    assert rank(list(V))==len(V)
    outside=len(h)==2**len(V)
    divisible=(len(V)==3 and not outside) or (len(V)==5 and v==V[0])
    return P[z]^P[z[None,:]^h[:,None]],outside,divisible


def run(i):
    d,*a=map(int,MODELS[i].split())
    T=sum(((X&m)==m).astype(int) for m in a)%2
    limit=COUNTS[i][0]
    assert limit<=62
    E=candidates(i,T,limit)
    @cache
    def bonus(v):return 2*odd_floor(top(T[labels(v)[0]]))
    tests=0
    rows=0
    for line in ROWS:
        j,g,b,e=map(int,line.split())
        if j!=i:continue
        rows+=1
        v=g>>45
        assert v and b<=limit and e<720
        q=T^np.bitwise_xor.reduce(Q[(g>>np.arange(45)&1)>0],axis=0)
        y=labels(v)
        r=min(dist(q[z]) for z in y)
        assert 3*(r+bonus(v))>e,(i,g,'zero')
        if b<E[0][0]:continue
        H=np.cumsum(np.sort(abs(wh(1-2*np.r_[q,q^par(X&v)])))[::-1])
        for m,U,a in E:
            if m>b:break
            D=2*((1208+3*m+7)//8)
            cap=min(e,int(H[1023+D//2]//32-128-4*D))//3
            F,out,simple=options(v,U,a)
            if out and r>cap:continue
            tests+=1
            add=bonus(v) if simple else 0
            for z in y:
                assert any(dist(q[z]^u)+add>cap for u in F),(i,g,m,U,a,cap)
    assert rows==COUNTS[i][1]
    print(i,'records',rows,'derivative candidates',len(E),'translation tests',tests,'left',0,flush=True)
    options.cache_clear()


if __name__=='__main__':
    assert __debug__
    for i in map(int,sys.argv[2:]):
        (prepare if sys.argv[1]=='prepare' else run)(i)
