"""Generate the moment matrices for the 8- and 9-dimensional cases."""
from collections import defaultdict, Counter
from functools import reduce
from itertools import combinations
from operator import xor

def xsum(xs):
    return reduce(xor,xs,0)

def eliminate(columns):
    pivots={}
    for i,x in enumerate(columns):
        v=1<<i
        while x:
            j=x.bit_length()-1
            if j not in pivots:
                pivots[j]=x,v
                break
            y,z=pivots[j]
            x^=y
            v^=z
        if not x:
            yield v

def free_columns(columns,n):
    seen=set()
    pivots={}
    for x in columns:
        while x:
            j=x.bit_length()-1
            if j not in pivots:
                pivots[j]=x
                break
            x^=pivots[j]
    return [i for i in range(n) if i not in pivots]

units=[1<<i for i in range(9)]
pairs=[p for p in range(512) if p.bit_count()==2]
triples=[p for p in range(512) if p.bit_count()==3]
def contractions(A):
    return [sum(1<<pairs.index(t^v) for t in A if t&v) for v in units]

def matrices(A,D):
    # One fixed syndrome followed by the contributions of all 36 quadratic terms.
    fixed=xsum(1<<(511^(a|b)) for a,b in combinations(A,2)
               if (a|b).bit_count()>=5)
    syn=[fixed]+[xsum(1<<(511^p^t) for t in A if not p&t) for p in pairs]
    C=[sum(1<<i for i in range(9) if (p|(1<<i)) in D) for p in pairs]
    K=list(eliminate(C))
    def project(z):
        H=[sum(((z>>(p|q))&1)<<i for i,q in enumerate(pairs)) for p in pairs]
        for u in K:
            g=xsum(h for i,h in enumerate(H) if (u>>i)&1)
            yield sum(((g&v).bit_count()&1)<<j for j,v in enumerate(K))
    def linear(z):
        for b in [0]+units:
            v=sum(((z>>(b|q))&1)<<i for i,q in enumerate(triples))
            yield v%(1<<64)
            yield v>>64
    return len(K),[list(project(z)) for z in syn],[t for z in syn for t in linear(z)]

forms=[list(map(int,l.split()[2:])) for l in open('orbits.txt') if l.startswith('9 ')]
weights=dict(tuple(map(int,l.split())) for l in open('weights.txt'))
assert len(forms)==len(weights)==349 and weights[0]==0
with open('qm','w') as out,open('aux','w') as aux:
 for i,A in enumerate(forms):
    m=weights[i]
    if i not in [6,7,8,10,13,15,16,19,44,62]:
        print(i,file=aux);continue
    D=set()
    for v,t in combinations(A,2):
        if not v&t:D.symmetric_difference_update([511^v^t])
    d=9-len(list(eliminate(contractions(D))))
    p=2*d+2 if D else 0
    n,g,extra=matrices(A,D)
    cols=free_columns(contractions(A),36)
    print(i,m,len(A),*A,*extra,file=aux)
    print(i,n,len(cols),0,p,*cols,*(x for j in [-1]+cols for x in g[j+1]),file=out)
