"""Rank-four elliptic parity, sum of two disjoint internal triples."""
from fractions import Fraction as Q
from itertools import product
from check_elliptic4 import lower_bound, word, xsum, linears
delta = sum(1<<w for w in range(128) if (w&7==0) != (w&56==0))
counts = [[(6,)],[(2,4)],[(0,2,2,2),(1,1,1,3)],[(0,0,0,1,1,1,1,2)]]
for rank,g,h in product(range(4),range(8),range(8)):
    q=[9<<j for j in range(rank)] + [64+(1<<i) for i in range(6) if ((g+(h<<3))>>i)&1]
    f=delta^xsum(word(m) for m in q)
    weights=[(f^l).bit_count() for l in linears]
    low=[min(w,128-w) for w in weights]
    m=min(low)
    p=lower_bound([7,56]+q)
    assert p>=2
    if g or h:
        assert m>=40 and p>=4
        continue
    assert m==[28,36,44,44][rank]
    assert len({w for w in weights if min(w,128-w)==m})==1
    if rank<=1:
        pos=9*rank
        assert weights[pos]==[28,92][rank]
        assert all(w>=m+8 for i,w in enumerate(low) if i!=pos)
        if not rank:
            assert set(low)=={28,52,60,64}
    assert sum(sorted(low)[:6])>=280
    for d,choices in enumerate(counts):
        r=16>>d
        for ns in choices:
            val=sum(min(n*b+(r-n)*Q(32,7)*max(0,18*(1-Q(b,64))-1) for b in set(low)) for n in ns)
            assert val>=280
for d,ns in enumerate([[],[2,4],[0,1,2,3],[0,1,2],[0,1]]):
    r=16>>d
    for n in ns:
        allowance=Q(5808,7)-(576-8*r+216-8*n+Q(240+68*(r-n),7))
        assert allowance<={1:61,2:50,3:36,4:20}[d]
        assert allowance<Q(248,7)+(16 if d==3 else 32)
print("Disjoint triples: all internal cross ranks, affine costs and matrix allowances checked.")
