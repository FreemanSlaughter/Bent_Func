from itertools import product
from check_high640 import spaces,span,rank,gl
from collections import Counter
def labels(r):
    F=[tuple(span(x)[1:]) for x in spaces(3,2)]
    C=F+[(i,) for i in range(1,8)]
    n=1<<(3-r)
    for d in product(C,repeat=n-1):
        inc=[tuple(i+1 for i,a in enumerate(d) if len(a)==1 or t in a) for t in range(1,8)]
        # affine support restriction among zero-polar labels
        if any(len(a)==2 or len(a)>3 or len(a)==3 and a[0]^a[1]^a[2] for a in inc):continue
        for e in product(range(1,8),repeat=8-n):
            D=[a+tuple(i+n for i,u in enumerate(e)if u==t) for t,a in enumerate(inc,1)]
            if any(len(a)==2 or len(a)>3 or len(a)==3 and a[0]^a[1]^a[2] for a in D):continue
            yield ((),)+d+tuple((t,) for t in e)
from functools import cache,reduce
import operator
def systems(r):
 if r==0:
    yield tuple(tuple(i for i in range(1,8) if not (i&z).bit_count()%2) if z else ()for z in range(8))
    return
 H=[tuple(map(int,h)) for h in gl if all(i<1<<(3-r) for i in h[:1<<(3-r)])]
 C=[()]+[(i,)for i in range(1,8)]+[tuple(span(b)[1:])for b in spaces(3,2)]
 G=[tuple(C.index(tuple(sorted(int(g[x])for x in t))) for t in C)for g in gl]
 @cache
 def canon(x):
    return min(tuple(g[i]for i in x)for g in G)
 seen=set()
 for L in labels(r):
    l=tuple(C.index(t)for t in L)
    if l in seen:continue
    for g in G:
        seen.add(tuple(g[i]for i in l))
    if any(canon(tuple(l[i]for i in h))<canon(l)for h in H):continue
    yield L
