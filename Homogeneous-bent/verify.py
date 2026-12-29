"""Exact finite checks for the constructions in homogeneous-bent.pdf.
Python 3.10+ with no third-party modules.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import combinations
from math import comb
from functools import reduce
from operator import xor

def require(ok):
    if not ok:
        raise ArithmeticError("verification failed")

def subsets(v, d):
    bits = [1 << i for i in range(v.bit_length()) if (v >> i) & 1]
    return (sum(c) for c in combinations(bits, d))

def cycle(v,k):
    return [((v << i) | (v >> (k-i))) & ((1<<k)-1) for i in range(k)]

def rank(vectors):
    basis = {}
    for v in vectors:
        while v and v.bit_length() in basis:
            v ^= basis[v.bit_length()]
        if v:
            basis[v.bit_length()] = v
    return len(basis)

def contract(h,v,d):
    out = set()
    for m in h:
        for sub in subsets(m & v,d):
            out.symmetric_difference_update({m ^ sub})
    return out

def cubic():
    for k in range(5,25):
        z = cycle(3,k)
        if k == 5:
            def terms(s):
                return {sum(1<<int(i) for i in a) for a in s.split()}
            h1, h2 = terms('012 023 034 124 134'), terms('014 023 123 124 234')
        else:
            h1 = set(cycle(11,k)) ^ {19}
            h2 = set(cycle(19,k))
        g1, g2 = [[sum(contract(h,v,2)) for v in z] for h in (h1,h2)]
        if k == 5:
            require(g1 == [4,17,1,3,8] and g2 == [16,24,19,4,2])
        else:
            require(g1 == [v^(16 if j==0 else 0) for j,v in enumerate(cycle(8,k))])
            require(g2 == cycle(16,k))
        require(all(rank(g)==k for g in (g1,g2,list(map(xor,g1,g2)))))
    print("Cubic pair and sum verified for k = 5,...,24.")

def cubic_rank():
    # Rows of h -> G, one bit per unknown cubic coefficient.
    for k in range(9,18):
        triples = list(subsets((1<<k)-1,3))
        indices = {t:i for i,t in enumerate(triples)}
        rows = []
        for v in cycle(23,k):
            for i in range(k):
                u = 1<<i
                row = sum(1 << indices[a|u] for a in subsets(v & ~u,2))
                rows.append(row)
        r = rank(rows)
        require(r==k*k)
        print(f"Cubic k={k}: rank {r} with {len(triples)} unknowns.")

def design():
    U = (1<<11)-1
    z = cycle(183,11)
    m = [U^v for v in z]
    require(all((u&v).bit_count()==3 for u,v in combinations(z,2)))
    require(rank(m)==11)
    h = set()
    for block in [U]+z+m:
        h.symmetric_difference_update(subsets(block,5))
    require(len(h)==385)
    for v,w in zip(z,m):
        require(not contract(h,v,2) and not contract(h,v,3))
        require(contract(h,v,4)==set(subsets(w,1)))
        require(not contract(h,v,5))
    def mv(cols,t):
        return reduce(xor,(v for i,v in enumerate(cols) if (t>>i)&1),0)
    for d in range(5):
        for t in subsets((1<<22)-1,d):
            b = t>>11
            y = (t&U) ^ mv(z,b)
            value = sum((a & y)==a for a in h) + (y & mv(m,b)).bit_count()
            require(value%2==0)
    print("22-input design: 385 terms of H, all contractions and 9109 low-weight tests passed.")

def translations():
    for s in range(1,11):
        e = 1<<s
        for d in (e,e+1):
            r = d+e-2
            require([i for i in range(1,d+1) if comb(e-2+i,i)%2] ==
                    ([1,e] if d==e else [1,e,e+1]))
    print("Complement expansion checked at e = 2,4,...,1024.")

def geometry(q,poly):
    # Small field tests of the line incidence conditions used in the proof.
    def mul(a,b):
        p=0
        while b:
            if b&1:
                p ^= a
            a <<= 1
            if a&q:
                a ^= poly
            b >>= 1
        return p
    def point(t,u,w):
        return (t*q+u)*q+w
    field = range(q)
    lines = [{point(t,mul(a,t)^b,mul(a,mul(t,t))^c) for t in field}
             for a in field for b in field for c in field]
    neighbors = [set() for _ in lines]
    for line in lines:
        for t in line:
            require(not (neighbors[t] & (line-{t})))
            neighbors[t].update(line-{t})
    for line in lines:
        seen = set()
        for t in line:
            others = neighbors[t]-line
            require(not seen & others)
            seen.update(others)
    print(f"Incidence and external-point conditions passed on {q**3} points over GF({q}).")

if __name__ == '__main__':
    cubic()
    cubic_rank()
    design()
    translations()
    geometry(4,0b111)
    geometry(8,0b1011)
