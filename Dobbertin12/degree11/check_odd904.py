"""Finite arithmetic in odd904.md, using only integer operations."""
from itertools import combinations, product
from check_upper712 import fwht

if not __debug__:
    raise RuntimeError('Assertions required')

assert 32*(78592-161*404-132*102) == 2688
assert 102 <= (7978752-16379*404)//13332 < 106
first = {}
second = {}
for r,s in product(range(-7,10,4),range(-1,2)):
    cost = 5544-88*r*r+176*r+1024*abs(s)-128*s+128*s*r-4224*(r in (-3,5))
    assert cost>=0
    if cost<=2688:
        first[r,s]=cost
    if cost==0:
        assert r!=1 and (not s or r==1-8*s)
for t,j in product(range(-127,129,4),range(-1,2)):
    cost = 960*abs(j)-124+116*t*t-704*t*j+8*(t-32*j)
    assert cost>=0
    if cost<=2688:
        second[t,j]=cost
assert set(first.values())=={0,512,1536,2048}
assert second=={(-7,-1):1792,(-3,-1):0,(-3,0):896,(1,-1):1920,
                (1,0):0,(1,1):0,(5,1):0}
costs = sorted((set(first.values())|set(second.values()))-{0})
partitions = [v for v in product(*(range(2688//c+1) for c in costs))
              if sum(i*c for i,c in zip(v,costs))==2688]
assert len(partitions)==2
for v in partitions:
    print('Rank six slack:',[(i,c) for i,c in zip(v,costs) if i])
    assert all(c in (896,1792) for i,c in zip(v,costs) if i)
for pair,c in second.items():
    if c in (0,896,1792):
        t,j=pair
        assert 4*j>=t-1
for a,b in [(0,3),(1,1)]:
    sols = []
    for sigma in range(-64,65,2):
        n2=1226-sigma//2+256+2*b
        p2=8*sigma-1024+n2+2*a
        if 2048+4*n2+40*a+12*p2==16384:
            sols.append(sigma)
    assert sols==[32]

S = {0,255,*(1<<i for i in range(8))}
P = {a^b for a,b in combinations(S,2)}
assert len(P)==45
bounds = []
for z in sorted(set(range(257))-S):
    n = 256 if z<256 else 512
    w = fwht([3*(x in S)+4*(x==z) for x in range(n)])
    assert all(a%4==2 for a in w)
    h = [(a//2)%8 for a in w]
    q = fwht([4-a for a in h])
    base = 13440+2048//n*sum(a*(8-a) for a in h)
    if z<256:
        cap = sum(max(0,q[x]) for x in range(n) if x not in S and x!=z)
        bounds.append(base-2*cap)
    else:
        assert q[:256]==[32*(-1)**(x.bit_count()//2) for x in range(256)]
        assert q[256]==-656
        assert q[257:]==[112 if x in P else -16 for x in range(1,256)]
        assert base-sum(max(0,a) for a in q)==26576
assert len(bounds)==246 and min(bounds)==29200
print('Rank eight, within V:',len(bounds),'positions, minimum',min(bounds),'>',28928)
print('Outside V: unconstrained minimum 26576, budget',28928-26576)
assert 28928-26576 == 2352 == 32*56+16*(80-45)
assert 32*60+16*(72-45)==2352
