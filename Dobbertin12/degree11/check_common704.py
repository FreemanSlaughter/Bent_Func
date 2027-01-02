"""The common period exclusion for ten-coordinate models in common704.md."""
from collections import Counter
from itertools import combinations
from math import isqrt
from pathlib import Path


def rank(vectors):
    pivots={}
    for v in vectors:
        while v:
            i=v.bit_length()
            if i not in pivots:
                pivots[i]=v
                break
            v^=pivots[i]
    return len(pivots)


def gram_floor(A):
    D={s for s,t in Counter(i|j for i,j in combinations(A,2) if not i&j).items() if t%2}
    r=[rank(sum(1<<(i|j) for j in D if not i&j)
            for i in range(1024) if i.bit_count()==k) for k in range(3)]
    assert r[0]==1
    return 4*(r[0]+r[1])+2*r[2]


def distance(A):
    """Bound the bias by summing the maximal absolute autocorrelations."""
    tensors=[[0]*10 for _ in range(10)]
    for m in A:
        for i in range(10):
            if not m>>i&1:continue
            for j in range(10):
                if i!=j and m>>j&1:tensors[i][j]^=m^(1<<i)^(1<<j)
    polars=[[0]*10]
    for plane in tensors:polars+=[[a^b for a,b in zip(plane,r)] for r in polars]
    ranks=Counter(map(rank,polars))
    assert all(k%2==0 for k in ranks) and sum(ranks.values())==1024
    bound=sum(n*(1024>>(k//2)) for k,n in ranks.items())
    return 512-8*(isqrt(bound)//16)


def radius_four(t):
    """Test distance at least five on a section of the inactive set."""
    zeros=[x for x in range(1024) if not t[x]%2]
    assert len(zeros)==672
    pivots={}
    for m in range(1024):
        if m.bit_count()>4:continue
        v=sum(1<<x for x in zeros if x&m==m)
        while v:
            i=v.bit_length()-1
            if i not in pivots:
                pivots[i]=v
                break
            v^=pivots[i]
    order=sorted(pivots,reverse=True)
    def syndrome(v):
        for i in order:
            if v>>i&1:v^=pivots[i]
        return v
    target=syndrome(sum(1<<x for x in zeros if t[x]&2))
    cols=[syndrome(1<<x) for x in zeros]
    small=set(cols+[0])
    small.update(a^b for a,b in combinations(cols,2))
    assert all(target^v not in small for v in small)
    return len(order),len(small)


def check():
    for family,number in [('high',24),('boundary',109)]:
        tests=[]
        for i,row in enumerate(Path(__file__).with_name(family+'704_models.txt').read_text().splitlines()):
            d,*M=map(int,row.split())
            if d!=10:continue
            assert all(0<=v<1024 and v.bit_count()<=3 for v in M)
            t=[sum((x&m)==m for m in M) for x in range(1024)]
            assert sum(a%2 for a in t)==352
            A=[m for m in M if m.bit_count()==3]
            mu=distance(A)
            c=gram_floor(A)
            assert mu>=312 and c>=56
            assert 9*(mu-128)+27*128>5048
            assert 22*((256+mu-352)//2)+9*mu+28*c>5048
            b=0
            if 9*352+28*c<=5048:
                print(family,i,'Gram',c,'quartic rank and syndrome count',*radius_four(t))
                b=12
            assert 30*b+28*c+9*352>5048
            tests.append((mu,c))
        print(family,len(tests),'minimum distance bound',min(x for x,y in tests),
              'minimum Gram floor',min(y for x,y in tests))
        assert len(tests)==number


if __name__=='__main__':
    assert __debug__
    check()
