"""An absolute Walsh sum on the product of two four-bit quadrics."""
from itertools import product, combinations_with_replacement
Q = lambda x: (x & (x >> 1) & 5).bit_count() % 2
U = [x for x in range(16) if Q(x)]
V = [x for x in range(16) if not Q(x)]
def transform(domain,vector):
    return [abs(sum(a*(-1)**((x&t).bit_count()) for x,a in zip(domain,vector)))
            for t in range(16)]
# Numerators of the price of an entry of magnitude 0,2,4,6,8,10.
p = (172,228,456,964,1572,2436)
# The characters up to sign on U are exactly the even sign patterns.
rows = {tuple((x&t).bit_count()%2^b for x in U) for t in range(16) for b in [0,1]}
assert len(rows)==32 and all(sum(row)%2==0 for row in rows)
for z in combinations_with_replacement(range(6),6):
    for s in [1,-1]:
        v = [2*i for i in z]
        v[0] *= s
        assert 19*sum(transform(U,v)) <= sum(p[i] for i in z)
mx = max(sum(p[w//2] for w in transform(V,v)) for v in product([1,-1],repeat=10))
assert mx==5856 and 6*mx < 1856*19
print('Rectangle bound',6*mx,'/ 19 < 1856')
