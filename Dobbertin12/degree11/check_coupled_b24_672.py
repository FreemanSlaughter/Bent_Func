"""Two groups of b24 budget pairs, numbered by zero-based index in b24_masks672.txt."""
from collections import Counter
import ctypes as ct
from pathlib import Path
import numpy as np
import check_high656hi as H
from check_last624e import rows
from check_r10pairs import rank

H.W = 672
lib = ct.CDLL('./coupled.so')
assert lib.setup() == 200787

def ptr(x):
    return ct.c_void_p(x.ctypes.data)

def radicals(p):
    return [frozenset(z for z in range(1,256)
                      if all((z & y).bit_count()%2 == 0 for y in rows(int(q)))) for q in p]

def check_high(p):
    R = radicals(p)
    assert all(len(r)==3 and 128 in r for r in R)
    t = rank(list(set.union(*(set(r) for r in R))))
    m = max(Counter(R).values())
    assert t >= 5 and m == 2
    return t

def check_mixed(p, steps):
    R = radicals(p)
    assert all(128 in r and len(r) in (3,15) for r in R)
    cap = max(e for b,e in steps)
    n = np.zeros(1, np.int32)
    stat = lib.stationary(ptr(p), 128, 128, cap, ptr(n))
    mov = lib.moving16(ptr(p))
    assert stat > cap and mov > cap
    # Cliques for the exact set of 24s. For each relevant budget all other
    # weights are at least 28. Check every allowed value of a below 32.
    edges = [[(lib.ranks(int(u),int(v)) >> 5) <= 7 for u in p] for v in p]
    for b,e in steps:
        for mask in range(256):
            L = [i for i in range(8) if mask >> i & 1]
            if 3*(224-4*len(L)) > e: continue
            if not all(edges[i][j] for i in L for j in L): continue
            S = {R[i] for i in L if len(R[i]) == 3}
            assert b-8 < 32 and len(S) >= (2 if b-8 >= 28 else 1)
    return int(n[0]),stat,mov

def main():
    d,A,get,top=H.prepare('b24')
    assert d == 10 and len(A) == 19
    masks=H.masks('b24',d)
    records=Path(__file__).with_name('b24_masks672.txt').read_text().splitlines()
    assert len(records) == 51
    high=Counter()
    mixed=0
    for i,line in enumerate(records):
        g,*v=line.split()
        g=int(g)
        pairs=[tuple(map(int,t.split(':'))) for t in v]
        x=get(g)
        mu=H.slopes(d,g,top,masks)
        if (33,672) in pairs:
            # Take the first coupled cut with all ranks six.
            j=next(k for k,q in enumerate(H.sj.ranks(x)) if mu[k] and all(q==3))
            assert mu[j] == 128 and all(x[j]>>21 == 0)
            high[j,check_high(x[j])] += 1
        if i in (6,21,22,26,27):
            steps=[(b,e) for b,e in pairs if e>611]
            assert steps and mu[1] == 128 and all(x[1]>>21 == 0)
            p=np.ascontiguousarray(x[1],np.int32)
            result=check_mixed(p,steps)
            print(i,g,len(steps),*result)
            mixed+=len(steps)
    assert high.total()==20 and mixed==12
    print('33:672 by (cut, span dimension)',sorted(high.items()))
    print('pairs excluded',high.total()+mixed)

if __name__=='__main__': main()
