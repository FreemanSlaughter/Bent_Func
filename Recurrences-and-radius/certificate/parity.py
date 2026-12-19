"""Linearize the remaining mixed moments, then check a quadratic polynomial."""
from sieve import E,T,packed,candidates
from orbit import representatives,span
from itertools import combinations,product
from collections import Counter
from functools import reduce
from operator import xor

def preimages(columns,targets):
    # Binary column elimination, retaining the combinations used.
    piv={}
    null=[]
    def lower(value,mask):
        while value:
            bit=value&-value
            if bit not in piv:break
            b,m=piv[bit]
            value^=b
            mask^=m
        return value,mask
    for j,c in enumerate(columns):
        v,m=lower(c,1<<j)
        if v:piv[v&-v]=(v,m)
        else:null.append(m)
    ans=[]
    for t in targets:
        v,m=lower(t,0)
        if v:return None
        ans.append(m)
    return ans,null

def combine(values,mask):
    return reduce(xor,(x for j,x in enumerate(values) if mask>>j&1),0)

def check(S,L,octads=None):
    # List singles once, then the first and second members of each pair.
    P=S+list(L)*2
    n=len(S)
    assert len(P)==30
    U=[packed(p>>i&1 for p in P) for i in range(6)]+[(1<<30)-1]
    for a,b,c in product(U,repeat=3):
        assert (a&b&c).bit_count()%2==0
    cols=[E[p] for p in P]
    if octads is None:
        starts,K=preimages(cols,T)
        # Choose a basis for the variations of the pair differences.
        delta=[((m>>n)^(m>>(n+len(L))))&((1<<len(L))-1) for m in K]
        D=[m for i,m in enumerate(K) if preimages(delta[:i],[delta[i]]) is None]
        assert len(D)<=1
        # Cross-check that every kernel vector's pair differences are covered.
        diff=lambda m: ((m>>n)^(m>>(n+len(L))))&((1<<len(L))-1)
        assert set(delta)<=set(map(diff,span(D)))
    else:
        starts=[packed(p in a for p in L) for a in octads]
        assert [combine(cols,m) for m in starts]==T
        D=[]
    # Homogeneous shifts with pair differences fixed. These consist of
    # arbitrary equal pair bits and changes on the singles in ker E_S.
    (_,),single=preimages(cols[:n],[0])
    shifts=single+[(1<<(n+j))|(1<<(n+j+len(L))) for j in range(len(L))]
    assert all((a&b&c).bit_count()%2==0 for a,b,c in product(shifts,repeat=3))
    assert all((a&b&u).bit_count()%2==0 for a,b,u in product(shifts,shifts,U))
    def triple(v):
        return [(v>>(30*i))&((1<<30)-1) for i in range(3)]
    def mixed(v):
        return packed((a&b&u).bit_count()%2 for a,b in combinations(triple(v),2) for u in U)
    def final(v):
        x,y,z=triple(v)
        return (x&y&z).bit_count()%2
    directions=[d<<(30*i) for i in range(3) for d in shifts]
    okay=False
    for change in product(span(D),repeat=3):
        base=sum((x^y)<<(30*i) for i,(x,y) in enumerate(zip(starts,change)))
        at_base=mixed(base)
        system=preimages([mixed(base^d)^at_base for d in directions],[at_base])
        if system is None:continue
        (part,),kernel=system
        origin=base^combine(directions,part)
        basis=[combine(directions,m) for m in kernel]
        assert mixed(origin)==0
        # On this affine space the last moment has degree at most two.
        assert not final(origin)
        assert all(not final(origin^x) for x in basis)
        assert all(not final(origin^x^y) for x,y in combinations(basis,2))
        okay=True
    return okay

def nonzero():
    result=Counter()
    print('Weight, polar orbit size, candidate lists, reduced lists, even completions possible')

    for S,size in representatives():
        if not S:continue
        translations=[i for i in range(64) if sorted(x^i for x in S)==S]
        pool=list(candidates(S))
        reps={min(tuple(sorted(x^i for x in P)) for i in translations) for P in pool}
        controls=sum(check(S,L) for L in sorted(reps))
        w=len(S)
        print(w,size,len(pool),len(reps),controls,flush=True)
        result[w,'polar']+=size
        result[w,'orbits']+=1
        result[w,'candidates']+=len(pool)
        result[w,'checked']+=len(reps)
        result[w,'control']+=controls
    for w,expected in [(16,(651,2,1920,120,54)), (24,(18228,7,704,176,21)),
                       (28,(13888,8,344,344,1))]:
        actual=tuple(result[w,t] for t in ('polar','orbits','candidates','checked','control'))
        assert actual==expected
        print('w=%d: %d projection cases, %d allow parity zero, 0 allow parity one.' %
              (w,actual[3],actual[4]))
if __name__=='__main__':nonzero()
