"""Find projections that satisfy the single-Z moment equations."""
from orbit import mul,span,pairs,representatives
from itertools import combinations,combinations_with_replacement
def packed(bits):
    return sum(v<<i for i,v in enumerate(bits))
def ev(p):
    return 1+2*p+128*packed((p>>i)&(p>>j)&1 for i,j in pairs)

def B(i,j,k):
    return (mul(mul(1<<i,1<<(j-3)),1<<k)&1) if i<3<=j else 0

E=[ev(p) for p in range(64)]
T=[128*packed(B(i,j,k) for i,j in pairs) for k in range(3)]

def reducer(basis):
    # Each newly inserted vector is zero at every previously used pivot.
    pivots={}
    def project(x):
        for bit,v in pivots.items():
            if x&bit:x^=v
        return x
    for x in basis:
        y=project(x)
        if y:pivots[y&-y]=y
    return project

def candidates(S):
    r=(30-len(S))//2
    modS=reducer(E[p] for p in S)
    v=[modS(e) for e in E]
    target={modS(t) for t in T}
    if r<=3:
        pool=range(64)
        for P in combinations_with_replacement(pool,r):
            if target.issubset(span(v[i] for i in P)):yield P
        return

    # r=7. Quotient by the three targets as well.
    target_span=set(span(target))
    assert len(target_span)==8
    modT=reducer(target)
    w=[modT(x) for x in v]
    W=sorted(set(w)-{0})
    tested=set()
    for d in range(5):
        for D in combinations(W,d):
            sub=frozenset(span(D))
            if len(sub)!=1<<d or sub in tested:continue
            tested.add(sub)
            pool=[i for i,x in enumerate(w) if x in sub and v[i]]
            if len(pool)<d+3:continue
            red=reducer(v[i] for i in pool)
            if not any(map(red,target)):
                # Rank d+3 is necessary. No eligible pool exists with d<4.
                # At d=4 the seven selected columns must all be independent.
                assert d==4
                for choices in combinations(pool,7):
                    if target.issubset(span(v[i] for i in choices)):yield choices
if __name__=='__main__':
    for S,sz in representatives():
        if S:
            C=list(candidates(S))
            print(len(S),sz,len(C),flush=True)
