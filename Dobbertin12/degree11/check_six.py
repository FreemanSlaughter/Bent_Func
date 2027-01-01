"""Elementary enumeration of six-variable cubic forms and their bias maxima."""
from itertools import combinations
triples = [a for a in range(64) if a.bit_count()==3]
pairs = [a for a in range(64) if a.bit_count()==2]
def image(a):
    return 1 << triples.index(a)
cycle = [image(((a<<1)&63)|(a>>5)) for a in triples]
shear = [image(a) ^ (image(a^3) if a&3==1 else 0) for a in triples]
def extend(linear):
    out=[0]
    for v in linear:
        out.extend([x^v for x in out])
    return out
def table(a):
    return sum(1<<x for x in range(64) if (x&a)==a)
def fwht(v):
    k=1
    while k<64:
        for i in range(0,64,2*k):
            for j in range(i,i+k):
                v[j],v[j+k]=v[j]+v[j+k],v[j]-v[j+k]
        k*=2
    return v
C,S=extend(cycle),extend(shear)
quadratics=extend([table(a) for a in pairs])
seen=bytearray(1<<20)
for seed in range(1<<20):
    if seen[seed]: continue
    seen[seed]=1
    orbit=[seed]
    for a in orbit:
        for v in (C[a],S[a]):
            if not seen[v]:
                seen[v]=1
                orbit.append(v)
    monomials=[a for j,a in enumerate(triples) if seed>>j & 1]
    c=0
    for a in monomials: c^=table(a)
    peak,count=0,0
    for q in quadratics:
        v=c^q
        coeff=list(map(abs,fwht([1-2*((v>>i)&1) for i in range(64)])))
        m=max(coeff)
        if m>peak: peak,count=m,0
        if m==peak: count+=coeff.count(m)
    print(seed,len(orbit),monomials,32-peak//2,count)
