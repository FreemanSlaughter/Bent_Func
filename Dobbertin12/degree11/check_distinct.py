"""Local data for distinct two-triple images. Run from the degree11 directory."""
from itertools import product
from fractions import Fraction as Q
from check_elliptic4 import word,xsum,linears
delta = sum(1<<w for w in range(128) if (w&7==0) != (w&56==0))
for rank,g,h in product(range(4),range(8),range(8)):
    # Reduce B by changes of coordinates within each triple.
    mon=[9<<j for j in range(rank)] + [64+(1<<i) for i in range(6) if ((g+(h<<3))>>i)&1]
    f=delta^xsum(word(m) for m in mon)
    w=[(f^l).bit_count() for l in linears]
    low=[min(b,128-b) for b in w]
    m=min(low)
    assert all(b%4==0 for b in w)
    if g or h:
        assert m>=40 and (m!=40 or low.count(m)<=2)
    elif rank==0:
        assert w[0]==28 and min(low[1:])==52
    elif rank==1:
        assert w[9]==92 and low.count(36)==1
        assert set(low)=={36,44,52,60,64}
        assert low.count(44)==2 and 84 not in w
    else:
        assert m>=44 and len({b for b in w if min(b,128-b)==m})==1
for d,n in enumerate([0,4,3,2,1]):
    if d:
        spare=Q(24,7)+8*n-Q(68,7)*((16>>d)-n)
        assert spare<=(0 if d==1 else Q(136,7))
print("Rank four 1280, distinct two-triple images. Cell weights and allowances verified.")
