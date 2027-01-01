"""Exact arithmetic checks for balanced rank four with quadratic internal slices."""
from itertools import combinations, product
from fractions import Fraction as Q

def span(basis):
    rows = [0]
    for x in basis:
        rows += [x ^ y for y in rows]
    return rows

def wt(x):
    return x.bit_count()

u = (1 << 32) - 1
x = [sum(1 << a for a in range(32) if (a >> i) & 1) for i in range(5)]
t = (x[0]&x[1]) ^ (x[2]&x[3]) ^ x[4]
a0 = u ^ t
a1 = t
aff = span(x + [u])
quadratic = span([a&b for a,b in combinations(x,2)])
assert wt(t) == 16 and len(aff) == 64 and len(quadratic) == 1024
assert min(wt(a&a0) for a in aff[1:]) == 6
for b in aff[1:32]:
    for c in (b,u^b):
        n = wt(c&a0)
        assert n in (6,8,10)
        assert (n==8) == ((c >> 16) == (c & 65535))
        assert min(wt(a&c&a0) for a in aff if a&c) == {6:2, 8:2, 10:4}[n]
        if n==8:
            assert min(wt(a&c&a1) for a in aff if a&c) == 2
for b,c in combinations(aff[1:32],2):
    counts = sorted(wt(p&q&a0) for p in [b,b^u] for q in [c,c^u])
    assert counts in ([4,4,4,4], [2,4,4,6])
for q in quadratic:
    vals = [q^a for a in aff]
    mn = min(map(wt,vals))
    assert mn in (0,8,12)
    assert all(wt(a&a0) % 2 == 0 and (a&a0 or a in (0,t)) for a in vals)
    if mn == 8:
        assert all(wt(a&a0) >= 2 for a in vals)
    for c in aff[1:]:
        if wt(c&a0) == 10:
            assert all(a&c&a0 or (a&c) in (0,t&c) for a in vals)
print("Balanced rank four: all 65,536 five-bit quadratics and index section bounds verified.")

# The shifted bound using m internal frequencies, and optional extra parity charge p.
def fails(s,m,p=0):
    diff = Q(7,2)*s + Q(1,8) + p - 1
    return diff > 0 and diff*diff > 64*m
assert fails(7,8) and fails(Q(19,2),16) and fails(9,10)
assert all(fails(s,1<<h) for h,s in enumerate([8,5,Q(15,2),9,Q(19,2)]))
for h in (5,6):
    assert 10*(1-Q(1,2**h)) + 1-Q(2,2**h) > Q(21,2)
survivors = []
for h in range(2,7):
    for r in range(1,h):
        j = h-r
        s = 8*(1-Q(1,2**r)) + Q(16-[16,10,6,4,2,1,0][j],2)
        if s<=Q(21,2) and not fails(s,2**h):
            survivors.append((j,r))
assert survivors == [(1,4)]

# Recompute the half-rank table, allowing both choices for the six-point class.
cost = [0,Q(1,4),Q(3,8),Q(7,16)]
pairs = {}
for j,k,f,g in product(range(4),repeat=4):
    if j>k or f>g or max(1,k-j,g-f)>min(j+k,f+g):
        continue
    for i,n in enumerate([8,6]):
        s = 16*(cost[j]+cost[k]) + (16-n)*cost[f] + n*cost[g] + int(j==0 and n==6)
        if s <= Q(21,2):
            pairs.setdefault((10*j+k,10*f+g),[None,None])[i] = s
assert pairs == {(1,1):[6,6.5], (1,11):[8,9], (1,12):[9,9.75],
                 (1,22):[10,None], (1,23):[10.5,None], (2,2):[9,9.25],
                 (2,11):[10,None], (3,3):[10.5,None],
                 (11,1):[10,9.5], (11,2):[None,10.25]}
assert fails(9,16,7*Q(3,8))
for s,n in [(10,6),(Q(39,4),8),(Q(21,2),2)]:
    assert Q(7,2)*s+Q(1,8)+n*Q(3,8) > 37
print("Balanced rank four: constant and varying matrix comparisons verified.")
