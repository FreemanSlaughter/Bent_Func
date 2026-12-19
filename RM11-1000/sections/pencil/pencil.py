"""Pencil test for scalar-invariant signs on GF(8)^3 x GF(2)^2."""
from collections import Counter
from functools import cache
from itertools import product
from math import prod

SIGNS = list(product((1, -1), repeat=4))
ZERO = (0,)*4
def add(x, y):
    return tuple(a+b for a,b in zip(x,y))
def sub(x, y):
    return tuple(a-b for a,b in zip(x,y))
def mod(x):
    return tuple(a%3 for a in x)
def half_hadamard(x):
    a,b,c,d = x
    assert (a+b+c+d)%2 == 0
    return (a+b+c+d)//2, (a-b+c-d)//2, (a+b-c-d)//2, (a-b-c+d)//2

def distances():
    # Signed columns of the Walsh matrix are precisely these eight tuples.
    steps = [s for s in SIGNS if prod(s)==1]
    queue = [ZERO]
    cost = {ZERO:0}
    for x in queue:
        for v in steps:
            y = mod(add(x,v))
            if y not in cost:
                cost[y] = cost[x]+1
                queue.append(y)
    assert len(cost)==81
    for y,d in cost.items():
        h = half_hadamard(tuple(2*a for a in y))
        assert sum(t%3!=0 for t in h)==d
    print("Costs on the 81 residues", sorted(Counter(cost.values()).items()))
    return cost

@cache
def points(y):
    # Minimum cost of eight signs with prescribed sum, skipping costs > 11.
    values = [(b,dist[mod(sub(y,b))]) for b in SIGNS]
    best = {ZERO:0}
    for _ in range(8):
        new = {}
        for t,c in best.items():
            for b,d in values:
                if c+d>11:
                    continue
                u = add(t,b)
                if c+d < new.get(u,12):
                    new[u] = c+d
        best = new
    return best

def lines(branch):
    A = (1,-1,-1,-1) if branch==1 else (1,1,1,1)
    choices = (-3,-1,1,3) if branch==1 else (-2,0,2)
    candidate = {b:[] for b in SIGNS}
    for p in product(choices,repeat=4):
        C = half_hadamard(p)
        if any(c%2==0 for c in C):
            continue
        count = sum(abs(a)==1 for a in p) if branch==1 else p.count(0)
        table = points(mod(sub(A,C)))
        for b in SIGNS:
            cost = table.get(sub(C,b),12) # 12 denotes anything above 11
            candidate[b].append((C,count,cost))
    return A,candidate

def possible(rows, target):
    # Try a multiset of nine rows. Each of the five sums must be exact.
    if not rows:
        return False
    lower = [tuple(map(min,zip(*rows[i:]))) for i in range(len(rows))]
    upper = [tuple(map(max,zip(*rows[i:]))) for i in range(len(rows))]
    @cache
    def visit(start, k, remaining):
        if k==0:
            return not any(remaining)
        for i in range(start,len(rows)):
            if any(a<k*b or a>k*c for a,b,c in zip(remaining,lower[i],upper[i])):
                break
            if visit(i,k-1,sub(remaining,rows[i])):
                return True
        return False
    return visit(0,9,target)

def run():
    A, cases = lines(2)
    for z in [1,3]:
        counts = Counter(d for options in cases.values() for C,k,d in options if k==z)
        print("B2 zeros",z,"costs (12 means >=12)",sorted(counts.items()))
        assert min(counts) > (9 if z==1 else 0)

    A, cases = lines(1)
    print("B1 off-pencil marks, candidate (center,line) pairs, centers surviving")
    for n in range(12):
        total = 0
        hits = 0
        for b,options in cases.items():
            target = tuple(a+8*t for a,t in zip(A,b))+(36-n,)
            rows = [C+(k,) for C,k,d in options if d<=n]
            total += len(rows)
            if possible(rows,target):
                hits += 1
                # Check the hypotheses for the final parity argument.
                assert n==8 and sum(a*t for a,t in zip(A,b))==0
                for C,k,d in options:
                    if d<=8:
                        T = tuple(a*t for a,t in zip(A,C))
                        assert (k,sorted(T)) in [(4,[1]*4),(3,[-1,-1,-1,3]),(0,[3]*4)]
        print(n,total,hits)
        assert hits == (6 if n==8 else 0)

if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    dist = distances()
    run()
