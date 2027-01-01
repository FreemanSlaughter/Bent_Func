"""Finite geometry for the balanced rank-four, cell-constant J argument."""
from itertools import combinations
from fractions import Fraction as Q

def subspaces(n):
    for d in range(n+1):
        for pivots in combinations(range(n),d):
            free = [(i,j) for i,p in enumerate(pivots)
                    for j in range(p+1,n) if j not in pivots]
            for s in range(1 << len(free)):
                rows = [1 << p for p in pivots]
                for a,(i,j) in enumerate(free):
                    if s >> a & 1:
                        rows[i] |= 1 << j
                yield rows

def T(v):
    return int((v & 3 == 3) ^ (v & 12 == 12) ^ bool(v & 16))

def lift(x):
    return x + 16*(1-T(x))

def project(rows, v):
    return sum((((v & r).bit_count() & 1) << i) for i,r in enumerate(rows))

partitions = []
for rows in subspaces(4):
    if len(rows) != 2:
        continue
    cells = [[lift(x) for x in range(16) if project(rows,x)==i] for i in range(4)]
    if all(a^b^c^d==0 for a,b,c,d in cells):
        partitions.append(cells)
assert len(partitions)==15

# Maximal expected absolute value of an integer with fixed parity
# (the parity of n) and second moment n, by linear interpolation.
def absolute(n):
    if n==0:
        return 0
    x=n%2
    while (x+2)**2<=n:
        x+=2
    return x+Q(n-x*x,2*x+2)

def shape(rows):
    fibers = [[sum(T(x)==t and project(rows,x)==b for x in range(32))
               for b in range(1<<len(rows))] for t in [0,1]]
    dimensions = [[len({project(rows,x) for x in plane}).bit_length()-1
                   for plane in partition] for partition in partitions]
    return max(fibers[0]), tuple(sorted(n for n in fibers[1] if n)), dimensions

weights = [0,0,16,32,46]
survive = set()
count = 0
for rows in subspaces(5):
    m, sizes, dimensions = shape(rows)
    l = len(rows)
    for k in range(4):
        if 2*k+l > 6:
            continue
        lower0 = 28*(1-Q(m,16*2**k))
        gain = Q(max(sum(weights[k+d] for d in dim) for dim in dimensions),4*256)
        bound = 1+2**(k+1)*sum(absolute(n) for n in sizes)
        for p in range(1,8):
            count += 1
            # p/16 is the mass of J=1
            beta = max(Q(0),1-Q(p,4))
            lower = lower0 + 7*p + 192*min(Q(1,2),beta)*gain
            lower_weighted = lower0 + Q(91,100)*7*p + 192*min(Q(1,2),Q(91,100)*beta)*gain
            if lower <= bound and lower_weighted <= 46:
                survive.add((k,l,p,m,sizes,gain,lower,bound))
print("Tested", count)
for case in sorted(survive):
    print(*case)
