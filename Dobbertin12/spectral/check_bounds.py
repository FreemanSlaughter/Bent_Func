"""Verify the short numerical comparisons in the degree-nine notes."""
from fractions import Fraction as Q

# rank2.md after averaging, multiplying by 1024.
poss = [(b,c) for c in range(128,341) for b in range(341-c)
        if b*(1024-c)+768*c >= 276*1024]
assert poss
assert all(7*(b+c) >= 2336 for b,c in poss)
assert all(Q(768-c,28) > 510-Q(3,2)*(b+c) for b,c in poss)
print("Rank-two comparison verified for",len(poss),"integer weight pairs after averaging.")

# upper.md, c>536. The second inequality is the quadratic moment bound.
cases = []
for c in range(540,2049,4):
    for e in range(0, 23, 4):
        if 28*e < 768-c:
            continue
        z = Q(416)-Q(3,4)*c-Q(e,2)
        if z < 0:
            continue
        assert z.denominator == 1 and c <= 548
        M = (4+e)//8
        assert M <= 3
        n3 = (512+4*e-c-2*z)/2
        if n3 < 0 or n3.denominator > 1 or (M < 3 and n3):
            continue
        cases.append((c,e,int(z),int(n3)))
assert cases == [(540,20,1,25)]
assert all(x & (x-1) for x in (25,26))
print("Upper endpoint comparison verified. Before the affine-flat test:",cases)
