"""Upper limits for the same cubic parts at arbitrary residue weights."""
from itertools import combinations
from math import isqrt
from pathlib import Path
import numpy as np

from check_b619_688 import X, rank, pack, wh, support, wedge_rank, solutions

HERE=Path(__file__).resolve().parent
AXES=[1<<j for j in range(9)]
PAIRS=[x+y for x,y in combinations(AXES,2)]
QUADS=np.array([((X[:512]&i)==i).astype(np.int16) for i in PAIRS])


def mul(F,G):
    t=set()
    for i in F:
        for j in G:t^={i|j}
    return t


def part(F,d):
    return {i for i in F if i.bit_count()==d}


def extend(P,z):
    while z:
        t=z.bit_length()
        if t not in P:
            P[t]=z
            break
        z^=P[t]


def reduce_by(P,z):
    for t in sorted(P,reverse=True):
        if z>>(t-1)&1:z^=P[t]
    return z


def restriction(A,v):
    """Substitute the first bit of v, discarding lower terms."""
    b=v&-v
    w=[x for x in [*AXES,512] if x&v and x!=b]
    L=set()
    for i in A:
        if i&b:L^={i^b^j for j in w if not i&j}
        else:L^={i}
    return {(i&(b-1))|((i&~(b-1))>>1) for i in L}


def model_floor(A):
    """Two binary moment ranks for a section of C on ten variables."""
    assert any(sum((x|y|z)==t for x,y,z in combinations(A,3))%2
               for t in (1023^b for b in [*AXES,512]))
    D={1023^u for u in part(lift(A),6)}
    def r(d):
        return rank([pack(m^b for m in D if m&b==b)
                     for b in range(1024) if b.bit_count()==d])
    return r(2)+2*(1+r(1))


def lift(A):
    H=set()
    for x,y in combinations(A,2):H^={x|y}
    return H


def multiply_out(F,k,D):
    """Find one Boolean product F times a degree-k word with sixth part D."""
    R={}
    for cols in combinations(AXES,k):
        H=mul(F,{sum(cols)})
        a=pack(part(H,6))
        while a:
            j=a.bit_length()
            if j not in R:
                R[j]=a,H
                break
            x,y=R[j]
            a^=x
            H=H^y
    a,H=pack(D),set()
    while a:
        x,y=R[a.bit_length()]
        a^=x
        H^=y
    assert part(H,6)==D
    return H


def masks(A):
    """Possible phase quadratic parts on a side with a C section below 16."""
    H=lift(A)
    D=part(H,6)
    assert D
    V=[pack(part(mul(D,{j}),7)) for j in AXES]
    r=rank(V)
    if r not in (3,5,6):return ()
    basis={}
    for u in solutions(V,0):extend(basis,u)
    assert len(basis)==9-r
    F={0}
    for u in basis.values():F=mul(F,{j for j in AXES if j&u})
    k=6-len(basis)
    H0=multiply_out(F,k,D)
    P={}
    # Translations and arbitrary lower terms in the residual factor.
    for b in AXES:extend(P,pack(m^b for m in D if m&b))
    if k:
        for t in combinations(AXES,k-1):
            extend(P,pack(part(mul(F,{sum(t)}),5)))
    w=[reduce_by(P,pack(part(mul(A,{j}),5))) for j in PAIRS]
    target=reduce_by(P,pack(part(H^H0,5)))
    # Translations of the phase preserve absolute Walsh multisets.
    moves={}
    for b in AXES:
        extend(moves,sum(1<<PAIRS.index(m^b) for m in A if m&b))
    return {reduce_by(moves,z) for z in solutions(w,target)}


def caps(A):
    M=masks(A)
    if not M:return []
    y=sum(((X[:512]&i)==i).astype(np.int16) for i in A)
    out=[]
    # Defect 376. Take k entries from the known half spectrum.
    k=np.arange(188,1025)
    unknown=np.array([isqrt((1<<21)*(1212-int(t))) for t in k])
    for mask in M:
        z=y+((mask>>np.arange(36))&1)@QUADS
        h=abs(wh(1-2*(z%2)))
        known=np.cumsum(np.repeat(np.sort(h)[::-1]*2,2))[k-1]
        out.append(int((known+unknown).max()//32-128-4*376))
    return out


def run(name,i):
    line=(HERE/name).read_text().splitlines()[i]
    d,*m=map(int,line.split())
    assert d==10
    A=part(m,3)
    low=model_floor(A)
    tab=[]
    for v in range(1,1024):
        a=restriction(A,v)
        assert support(a)>=7 and wedge_rank(a)==9
        tab+=caps(a)
    best=max(tab,default=0)
    assert best<432
    # With zero slope use the paired energy bound.
    assert 280*376+192*2*low>121856
    print(name,i,low,len(tab),best,flush=True)


if __name__=='__main__':
    assert __debug__
    for group in ((-7,1,9),(-3,5)):
        for u in group:
            for v in group:
                avg=(u+v)//2
                delta=(u-v)//2
                assert 4*(8-avg)**2 >= 4+3*delta**2-16*((u==1)+(v==1))
    for i in (6,7,8,19,20,22,23,26,27,28,29):run('boundary688_models.txt',i)
    for i in (10,11,12):run('high688_models.txt',i)
