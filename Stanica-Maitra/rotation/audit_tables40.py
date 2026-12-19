"""Cross-check all row files generated for the 12-family computation.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Run in the rotation directory with the input folder as first argument.
File names are zero-based indices in remaining.tsv filtered by magnitude 40,
followed by .in. Uses extreme.py only to get the list of basis masks.
"""
import sys
from pathlib import Path
from functools import reduce
from operator import xor
from csv import DictReader
from random import Random
sys.path.insert(0,str(Path.cwd()))
from extreme import basis

def bits(n):
    while n:
        yield (n&-n).bit_length()-1
        n&=n-1

def shift(v,i):
    return ((v<<i)|(v>>(7-i)))&127

def orbit(v):
    return {shift(v,i) for i in range(7)}

def support(u):
    a,b=u>>7,u&127
    return {shift(x,i)*128+shift(y,i) for x,y in [(a,b),(b,a)] for i in range(7)}

def expand(v):
    return reduce(xor,(sum(1<<j for j in support(i)) for i in bits(v)),0)

def rank(v):
    piv={}
    for x in v:
        while x:
            i=x.bit_length()
            if i not in piv:
                piv[i]=x
                break
            x^=piv[i]
    return len(piv)

Z=[x for x in range(1,128) if x==min(orbit(x))]
labels=[z for d in [2,3,4] for z in Z if z.bit_count()==d]
def projection(v):
    return reduce(xor,(1<<labels.index(min(orbit((i>>7)|(i&127)))) for i in bits(v)),0)

def row(mask):
    T=expand(mask)
    # Evaluate via repeated binary subset summation, separately in the
    # two original layers. Then read at inputs (t+z,t).
    for d in reversed(range(14)):
        b=1<<d
        T^=(T&(((1<<16384)-1)//((1<<b)+1)))<<b
    return [sum(((T>>((t^z)*128+t))&1)<<t for t in range(128)) for z in Z]

def profile(q,d):
    edges={u for i in bits(q) for u in orbit(labels[i])}
    D={u for i in bits(d) for u in orbit(labels[i+8])}
    cubic=[k for k in labels[3:8] if ((127^k in D)+sum(1 for i in edges for j in edges if i<j and ((i|j)==127^k)))%2]
    masks=[]
    targets={}
    for l in range(16):
        terms=[z for k in cubic+[[1,3,5,9][i] for i in bits(l)] for z in orbit(k)]
        y=[1-2*(sum(not k&~x for k in terms)%2) for x in range(128)]
        if sum(y):continue
        w=[sum((-1)**((t&z).bit_count()%2)*y[t] for t in range(128)) for z in Z]
        if abs(w[-1])!=40:continue
        assert all(abs(r) in [0,8,16,24] for r in w[:-1])
        masks.append(l+sum(16<<labels[3:].index(k) for k in cubic))
        for sign in [1,-1]:
            t=[sign*r for r in w]
            code=targets.setdefault((t[0],quotient(t)),[0]*19)
            for j,z in enumerate(Z):
                if z.bit_count()==3:
                    code[j]|={-24:1,-8:2,8:4,24:8}[t[j]]
    return masks,{key+tuple(v) for key,v in targets.items()}

b=[m for _,m in basis()]
assert rank(expand(v) for v in b)==73
sig=list(map(projection,b))
piv=[sig.index(1<<j) for j in range(13)]
K=[m^(b[sig.index(sig[i])] if sig[i] else 0) for i,m in enumerate(b) if i not in piv]
assert len(K)==60 and not any(map(projection,K))
R=[row(m) for m in K]
assert all(not r[0] and r[18].bit_count() in (0,128) for r in R[25:])
J=K[25:]
# A constant flip of a row changes the recorded bit exactly for
# odd-weight z. Find the lexicographically least word of each coset
# by brute force, omitting the bit for z=1, tested separately.
H={0,1}
for t in R[55:]:
    assert all(u.bit_count() in [0,128] for u in t)
    x=sum(1<<i for i,z in enumerate(Z) if z.bit_count()%2 and t[i])
    H|={j^x for j in H}
learn=[j for j in range(19) if all(h.bit_length()!=j+1 for h in H)]
def quotient(t):
    assert all((w-8*z.bit_count())%16==0 for w,z in zip(t,Z))
    v=sum((w//16%2)<<i for i,w in enumerate(t))
    y=min(v^h for h in H)
    return sum(((y>>j)&1)<<i for i,j in enumerate(learn))
groups=0
cases=[r for r in DictReader(open('remaining.tsv'),delimiter='\t') if r['absolute_sum']=='40']
assert len(cases)==12
rng=Random(897403)
for i,case in enumerate(cases):
    f=open(Path(sys.argv[1])/(str(i)+'.in'))
    q,c,d,n=map(int,next(f).split())
    assert [q,c,d]==[int(case[k]) for k in 'QCD']
    masks,targets=profile(q,d)
    assert list(map(int,case['normalized_diagonal_masks'].split(',')))==masks
    provided={tuple(map(int,next(f).split())) for _ in range(n)}
    assert targets==provided,(i,targets,provided)
    z=q+c*8+d*256
    fixed=reduce(xor,(b[piv[k]] for k in bits(z)))
    O=row(fixed)
    for w in [O]+R:
        for value in w:
            lo,hi=map(int,next(f).split())
            assert value==lo+(hi<<64)
    n=int(next(f))
    eq=[tuple(map(int,next(f).split())) for _ in range(n)]
    for x in [0]+[1<<j for j in range(60)]+[rng.getrandbits(60) for _ in range(67)]:
        m=[128-2*reduce(xor,(R[j][k] for j in bits(x)),O[k]).bit_count() for k in range(19)]
        assert quotient(m)==reduce(xor,(u for h,u,_ in eq if not h&~x),0)
    sy=f.readline()
    if sy:
        for _ in range(int(sy)):
            v=list(map(int,next(f).split()))
            assert len(v)==26
            # Check that this abbreviated action lifts to a multiplier
            # fixing the projection. Each residual must be a change
            # affine in t, hence a combination of the final 35 bits.
            ok=False
            for u in range(2,7):
                def move(m):
                    def image(s):
                        y=sum(1<<((k//7)*7+(u*k)%7) for k in bits(s))
                        return min(support(y))
                    return sum(1<<image(s) for s in bits(m))
                if projection(move(fixed))!=z:continue
                residuals=J+[move(x) for x in J]
                for h,a in zip(K[:25]+[fixed],v):
                    residuals.append(reduce(xor,(K[j] for j in bits(a)),move(h)))
                residuals[-1]^=fixed
                if rank(residuals)==35:
                    ok=True
                    break
            assert ok
            groups+=1
print('Input files',len(cases),'verified symmetry actions',groups)
