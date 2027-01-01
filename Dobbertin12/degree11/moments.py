"""Build moment matrices and joint tests for the nine-bit cubic calculation.
Run in scratch space with orbits.txt, weights.txt and corrections as input.
"""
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
initial=[]
cases=[]
with open('qm','w') as out,open('aux','w') as aux:
    for i,A in enumerate(forms):
        m=weights[i]
        D=set()
        for v,t in combinations(A,2):
            if not v&t:
                D.symmetric_difference_update([511^v^t])
        d=9-len(list(eliminate(contractions(D))))
        p=2*d+2 if D else 16
        if i and 112*(5*m+6*p)<=106240:
            initial.append(i)
        if i not in initial or m<156:
            print(i,file=aux)
            continue
        cases.append(i)
        assert d>=3
        n,g,extra=matrices(A,D)
        assert n==36-d
        cols=free_columns(contractions(A),36)
        print(i,m,len(A),*A,*extra,file=aux)
        print(i,n,len(cols),(106240-560*m)//672-p,p,*cols,
              *(x for j in [-1]+cols for x in g[j+1]),file=out)
assert len(initial)==65
left=[i for i in initial if i not in cases]
assert left==list(range(1,14))+[15,16,19,21,32,44,47,62]
print('First bound leaves',len(initial),'nonzero classes. Testing',len(cases),'by moments and Fourier constraints.')
print('Classes below minimum weight 156:',*left)

touch={17,22,23,39,48,49,50,84}
values=defaultdict(dict)
for l in open('corrections'):
    i,q,w=map(int,l.split())
    values[i][q]=w
assert set(values)==touch
hits={138510359,675381255,675381271}
with open('joint','w') as out:
    for i in sorted(touch):
        delta=32 if i==49 else 24
        assert weights[i]==160
        v=values[i]
        pool=sorted(((q,x-160) for q,x in v.items() if x-160<=delta),key=lambda r:r[1])
        assert pool[0][1]==0
        if i==49:
            assert sum(not x for q,x in pool)==3
        cost={}
        for x,a in pool:
            if 2*a>delta:break
            for y,b in pool:
                c=2*(a+b)
                if c>delta:break
                cost[x^y]=min(c,cost.get(x^y,99))
        joint={}
        for j,c in cost.items():
            for z,u in pool:
                if u+c>delta:break
                t=z^j
                if t not in joint or joint[t]>c+u:
                    joint[t]=c+u
                if i==49 and t in hits:
                    assert u==32 and c==0
        print(i,delta,len(joint),file=out)
        for q,c in joint.items():print(q,c,file=out)
