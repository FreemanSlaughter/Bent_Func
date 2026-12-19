"""Exact block test for Kz=z in the 64-point argument. No dependencies."""
from collections import Counter, defaultdict
from itertools import product

def Q(x):
    return ((x & (x >> 1)) & 5).bit_count() % 2

def check():
    rows = [x for x in range(16) if Q(x)]
    H = [[(-1)**((u&i).bit_count()) for i in range(16)] for u in rows]
    # Kz=z iff the six Walsh coefficients of z on these rows vanish.
    # The two halves have identical transforms up to row signs.
    halves = defaultdict(Counter)
    for a in product((-5,-1,1,5),repeat=8):
        s = [1 if v>0 else -1 for v in a]
        def trans(v):
            return tuple(sum(x*y for x,y in zip(row,v)) for row in H)
        halves[trans(a)][trans(s)] += 1
    result = Counter()
    signs = [1 if u<8 else -1 for u in rows]
    for key,first in halves.items():
        mate = tuple(-a*b for a,b in zip(key,signs))
        for u,c in first.items():
            for v,d in halves.get(mate,{}).items():
                energy = sum((a+e*b)**2 for a,b,e in zip(u,v,signs))
                # <sgn z, K sgn z> = 16 - 2/16 * energy.
                assert energy in (0,96)
                result[16-energy//8] += c*d
    assert set(result)=={4,16}
    print('Block contributions and counts',sorted(result.items()))
if __name__=='__main__':
    if not __debug__: raise SystemExit("Enable assertions")
    check()
