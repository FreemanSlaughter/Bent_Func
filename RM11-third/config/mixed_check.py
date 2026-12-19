"""Final mixed cubic moment test on the surviving projections of model 11."""
from functools import lru_cache, reduce
from itertools import combinations, product
from operator import xor

E = (963,961,962,588,580,584,384,368,336,352,64,256,640,512,128,0)

def q(x):
    return (x & (x >> 1) & 341).bit_count() % 2

def dot(x,y):
    return (x & y).bit_count() % 2

T = tuple(e ^ reduce(xor, (v for v in E if q(v)), 0) for e in E)
weights = [sum(q(u ^ e) for e in E) for u in range(1024)]
assert set(weights) == {3,7,11,15}
cost = [(w-3)//4 for w in weights]
pairs = list(combinations(range(6),2))
G = [sum(1 << j for j,(i,k) in enumerate(pairs)
         if not (a & ((1 << i) | (1 << k)))) for a in range(64)]

@lru_cache(None)
def fibers(b,number,signed,mask,budget):
    """Minimum cost indexed by off-diagonal Gram entries in one fiber."""
    best = {}
    def add(start,t,s,h,m,c):
        if c > budget or abs(s) > t:
            return
        if t == 1:
            a = h ^ 63
            if a >= start and 1-2*q(a) == s:
                z = m ^ G[a]
                r = c + cost[64*b+a]
                if r <= budget:
                    best[z] = min(best.get(z,99),r)
            return
        for a in range(start,65-t):
            add(a+1,t-1,s-(1-2*q(a)),h^a^63,m^G[a],c+cost[64*b+a])
    add(0,number,signed,mask,0,0)
    return best

def mixed_survivors(f,g,x,c,loss):
    """Return the count passing. Arguments are the projection and xorloss table."""
    domains = {}
    for b in range(1,16):
        if not f[b]:
            assert x[b] == 0 and g[b] == 0
            continue
        low = int(loss[b,(f[b]+g[b])//2,(f[b]-g[b])//2,x[b]])
        domains[b] = fibers(b,int(f[b]),int(g[b]),int(x[b]),12-int(c)+low)
    pivots = [2,4,8,max((b for b in domains if b&1),key=lambda b:len(domains[b]))]
    assert all(b in domains for b in pivots)
    remaining = [b for b in domains if b not in pivots]
    dual = []
    for b in pivots:
        z = next(z for z in range(1,16) if all(dot(z,t)==(t==b) for t in pivots))
        target = reduce(xor,(G[v&63] for v in T if dot(z,v>>6)),0)
        dual.append((b,target,[i for i,t in enumerate(remaining) if dot(z,t)]))
    count = 0
    for choice in product(*(domains[b] for b in remaining)):
        total = sum(domains[b][p] for b,p in zip(remaining,choice))
        for b,target,indices in dual:
            value = reduce(xor,(choice[i] for i in indices),target)
            total += domains[b].get(value,99)
            if total > 12:
                break
        if total <= 12:
            count += 1
    return count
