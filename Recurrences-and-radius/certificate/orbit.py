"""Orbit representatives for all nonzero projected weights."""
from itertools import combinations

def mul(x,y):
    z=0
    for j in range(3):
        if (x>>j)&1:z ^= y<<j
    if z&16:z ^= 22
    if z&8:z ^= 11
    return z

def sites(mask):
    return [x for x in range(64) if mask>>x&1]

def span(v):
    a=[0]
    for x in v:a.extend([y^x for y in a])
    return a

units=[1<<i for i in range(6)]
rows=[sum(1<<x for x in range(64) if x&i) for i in units]
lin=span(rows)
J=(1<<64)-1
pairs=list(combinations(range(6),2))
quads=span([rows[i]&rows[j] for i,j in pairs])

def polar(f):
    # Encode the coefficient of each quadratic term by its second difference.
    return sum(((f ^ (f>>i) ^ (f>>j) ^ (f>>(i+j)))&1)<<k
               for k,(i,j) in enumerate(combinations(units,2)))

def action(g):
    # Pull a linear substitution on H back to its dual.
    y=[g(x&7,x>>3) for x in units]
    return [sum(((x&t).bit_count()%2)<<j for j,t in enumerate(y)) for x in range(64)]

def representatives():
    generators=[action(g) for g in (lambda x,y: y+8*x, lambda x,y: (x^y)+8*y,
                                    lambda x,y: mul(x,2)+8*y,lambda x,y: mul(x,x)+8*mul(y,y))]
    images=[]
    for g in generators:
        assert set(g)==set(range(64))
        # image of a truth table's support, taken modulo affine functions
        images.append(span(polar(sum(1<<g[x] for x in sites(r&s))) for r,s in combinations(rows,2)))
    used=set()
    for k,f in enumerate(quads):
        if k in used:continue
        block=[k]
        used.add(k)
        for a in block:
            for g in images:
                b=g[a]
                if b not in used:
                    used.add(b)
                    block.append(b)
        # Find a non-balanced representative, using complementation if needed.
        t=next(f^l for l in lin if (f^l).bit_count()!=32)
        if t.bit_count()>32:t^=J
        assert polar(t)==k
        yield sites(t),len(block)
    assert len(used)==32768

if __name__=='__main__':
    from collections import Counter
    print(Counter((len(S),size) for S,size in representatives()))
