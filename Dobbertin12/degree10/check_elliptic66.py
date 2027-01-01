"""Ranks when A and B have rank six, C=A+B has rank four."""
from itertools import combinations
from collections import Counter
from check_elliptic_one import rank, profile

def square(P):
    m=Counter(i|j for i,j in combinations(P,2) if not i&j)
    return {x for x,c in m.items() if c%2}

def dimension(P):
    return rank(sum(1<<(v^(1<<i)) for v in P if v>>i&1) for i in range(8))

def signature(P):
    r,s,t=profile(8,P)
    return (dimension(P),8-s,4*(2*r+2*s+t))

if __name__=='__main__':
    A={3,12,48}  # paired coordinates 12+34+56
    signatures=Counter()
    for support in [3+192,5+192,7+64,21+64,15,23]:
        m=6+(support>>6).bit_count()
        pairs=[x for x in range(256) if x.bit_count()==2 and (x|support)==support]
        assert len(pairs)==6
        for r in range(64):
            C={x for i,x in enumerate(pairs) if r>>i&1}
            B=A^C
            if dimension(C)!=4 or dimension(B)!=6: continue
            X,Y,Z=map(square,(A,B,C))
            ab,ac,bc=[signature(K) for K in (X^Y,X^Z,Y^Z)]
            assert ac==bc
            assert ab[2]>={8:144,7:112,6:96}[m]
            assert ac[2]>={8:152,7:128,6:96}[m]
            if m==7: assert ac[1]==0
            if ac[2]<128:
                assert support==15
                assert ac==(6,2,96)
                # The complementary pair P=56 gives both common factors.
                assert 48 in A and 48 in B
                for forms in (A,B):
                    assert all((i&15)==i for i in forms-{48})
                    assert dimension(forms-{48})==4
            signatures[(m,ab,ac)]+=1
    for line,n in sorted(signatures.items()):print(line,n)
