"""Diagonal dual tests for cyclic homogeneous quartics in 14 variables.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import combinations
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from invariant14 import S, bits, orbit, project, admissible, Q, D, reduced, span
from cases import permute, units
from radical14 import xor, Subspace
from random import Random

def layers(x):
    # Coordinate i is in layer i mod 2 at pair index i mod 7.
    return sum(1<<((i%7)+7*(i%2)) for i in bits(x))

def antipodal(mask):
    # Substitute (w,w+z) in the orbit sums.
    t=0
    for i in bits(mask):
        for j in orbit(S[i]):
            k=layers(j)
            a,b=k>>7,k&127
            u=a
            while True:
                t ^= 1<<((((a^u)|b)<<7)|u)
                if not u: break
                u=(u-1)&a
    return t

def table(mask):
    p=antipodal(mask)
    for i in range(14):
        d=1<<i
        p ^= (p & (((1<<16384)-1)//((1<<d)+1)))<<d
    return p

def basis():
    piv,L=reduced(1<<j for j in range(73))
    assert len(piv)==13 and len(L)==60
    def order(i):
        return (i>>7).bit_count(), (i&127).bit_count(),i
    E={}
    for k in L:
        t=antipodal(k)
        while t:
            i=max(bits(t),key=order)
            if i not in E:
                E[i]=t,k
                break
            t^=E[i][0]
            k^=E[i][1]
        assert t
    I=sorted(E,key=order,reverse=True)
    assert [order(i)[0] for i in I]==[2]*25+[1]*30+[0]*5
    return {project(v):v for v in span(piv)},[E[i][1] for i in I]

def cubes():
    reps=[s for s in range(16384) if s.bit_count()>=10 and s==orbit(s)[0]]
    for s in reps:
        v=layers(s)
        yield sum(1<<((x&127)<<7 | ((x>>7)^(x&127))) for x in range(16384) if x&~v==0)
    for z in front:
        # One representative of w,w+z.
        yield sum(1<<((w<<7)|z) for w in range(128) if not w&(z&-z))
front=[z for z in range(1,128) if z==orbit(z,7)[0]]
def equations(t,T,U):
    out={}
    for d in range(4):
        for I in combinations(range(60),d):
            u=(1<<16384)-1
            for j in I:u &= T[j]
            if d==0: C=[(t&m).bit_count() for m in U]
            elif d==3: C=[(u&m).bit_count() for m in U]
            else:
                v=t&u
                C=[(u&m).bit_count()-2*(v&m).bit_count() for m in U]
            r=2 if d==0 else 3-d
            assert all(not x%(1<<r) for x in C)
            val=sum(((x>>r)&1)<<i for i,x in enumerate(C))
            if val:out[sum(1<<j for j in I)]=val
    return out

def systems(Z):
    # Remove coefficients of all cubic monomials containing at least two
    # inner factors. Then the remaining quadratic-in-inner part is fixed.
    B=Subspace(v for k,v in Z.items() if k.bit_count()==3 and (k>>25).bit_count()>=2)
    P={k:B.project(v) for k,v in Z.items()}
    P={k:v for k,v in P.items() if v}
    assert all(k.bit_length()<=55 or (k>>25).bit_count()==1 for k in P)
    U=Subspace(v for k,v in P.items() if (k>>25).bit_count()==2)
    V=Subspace(U.project(v) for v in P.values())
    A=sorted(U.rows)
    L=sorted(V.rows)
    assert len(L)<=32 and len(A)<=64
    def pack(v,idx):
        return sum((v>>j&1)<<i for i,j in enumerate(idx))
    print('Ranks',len(B.rows),len(A),len(L),flush=True)
    lq={k:(pack(U.project(v),L),pack(v,A)) for k,v in P.items()}
    assert all(not a for k,(a,b) in lq.items() if (k>>25).bit_count()==2 or 55<k.bit_length()<=60)
    return lq

def prepare(q,c,d,path):
    proj=q+(c<<3)+(d<<8)
    assert admissible(proj)
    assert (q,d) in [(7,31),(1,5)]
    lifts,K=basis()
    x=lifts[proj]
    T=list(map(table,K))
    t=table(x)
    U=list(cubes())
    assert len(U)==127
    F=equations(t,T,U)
    target=sum((z.bit_count()&1)<<(108+i) for i,z in enumerate(front))
    # An extra variable in position 60 toggles the two right-hand sides.
    F[1<<60]=target
    rng=Random(140060)
    for _ in range(12):
        y=rng.getrandbits(60)
        tt=t^xor(T[j] for j in bits(y))
        assert all(not (tt&m).bit_count()%4 for m in U)
        assert xor(v for k,v in F.items() if k&~y==0)==sum(((tt&m).bit_count()%8//4)<<i for i,m in enumerate(U))
    L=systems(F)
    with open(path,'w') as out:
        print(len(L),file=out)
        for k,(a,b) in L.items():print(k,a,b,file=out)
    return x,K,U

def screen(q,c,d,out):
    from radical14 import truth
    lifts,K=basis()
    for v in [lifts[q+(c<<3)+(d<<8)],*K]:
        f=truth(v)
        print(*(f>>(j*64)&((1<<64)-1) for j in range(256)),file=out)

def low_degree_cases():
    # Quartic terms in opposite pairs are encoded by Q. On each four-set
    # the matching parity must equal the corresponding D coefficient.
    seen=set()
    for z in range(8192):
        if not admissible(z):continue
        q=z&7
        edges=[e for i in bits(q) for e in orbit(Q[i],7)]
        pf=sum((sum((a|b)==s for a,b in combinations(edges,2))%2)<<i for i,s in enumerate(D))
        if pf!=(z>>8):continue
        if z in seen:continue
        orbit_z={permute(z,u) for u in units}
        seen.update(orbit_z)
        yield q,(z>>3)&31,z>>8
    assert len(seen)==32

def compile_tools(tmp):
    for name in ['diagonal14','screen14']:
        run(['g++','-std=c++17','-march=native','-O3','-fopenmp',
             Path(__file__).with_name(name+'.cpp'),'-o',tmp/name],check=True)

def main():
    cases=sorted(low_degree_cases(),reverse=False)
    cases.sort(key=lambda t:-t[0])
    assert len(cases)==12
    print('Q C D, outer, consistent, trials, hits, then counts after frequencies')
    print('0 1 3 5 9 17 33 65 129 7 11 13 15 23 27 29 43 127 16383')
    with TemporaryDirectory() as folder:
        tmp=Path(folder)
        compile_tools(tmp)
        for q,c,d in cases:
            prepare(q,c,d,tmp/'poly')
            with open(tmp/'screen.in','w') as fout:
                screen(q,c,d,fout)
                fout.flush()
                with open(tmp/'poly') as inp:
                    run([tmp/'diagonal14'],stdin=inp,stdout=fout,check=True)
            with open(tmp/'screen.in') as inp:
                result=run([tmp/'screen14'],stdin=inp,check=True,capture_output=True,text=True)
            counts=list(map(int,result.stdout.split()))
            print(q,c,d,*counts,flush=True)
            assert len(counts)==23 and counts[-1]==0

if __name__=='__main__':
    main()
