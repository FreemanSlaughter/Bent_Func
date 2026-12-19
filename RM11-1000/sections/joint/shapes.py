"""Possible normalized signed nine-point spectra and a parity obstruction at K=63."""
from collections import Counter
from functools import reduce
from itertools import combinations
from operator import xor

def profiles():
    for r in range(4,9):
        units = [1<<j for j in range(r)]
        pool = sorted(set(range(1<<r))-set(units))
        for extra in combinations(pool,9-r):
            points = units + list(extra)
            if reduce(xor,points):
                continue
            evaluations = [sum((((z & x).bit_count() % 2) << j)
                               for j,z in enumerate(points)) for x in range(1<<r)]
            for mask in range(1<<(9-r)):
                if mask.bit_count()%2:
                    continue
                neg = mask<<r
                freqs = Counter(9-2*(row^neg).bit_count() for row in evaluations)
                assert set(freqs) <= {-7,-3,1,5,9}
                hist = tuple(freqs[j]*(1<<(8-r)) for j in (-7,-3,1,5,9))
                e = 0 if 0 not in points else 1-2*((neg>>points.index(0))&1)
                yield r,e,hist

def minimum_edges(s):
    vertices = range(1,8)
    # Construct the graph by determining its incident edges to earlier vertices,
    # then trying all incident edges to later vertices that give the prescribed sum.
    def go(i, required):
        if i == 8:
            return 0
        best = 100
        for mask in range(1<<(7-i)):
            chosen = [j for j in range(i+1,8) if (mask>>(j-i-1))&1]
            if reduce(xor,chosen,0) == required[i]:
                after = list(required)
                for j in chosen:
                    after[j] ^= i
                best = min(best,len(chosen)+go(i+1,after))
        return best
    return go(1,[0]+[i^s for i in vertices])

if __name__=='__main__':
    shapes = sorted(set(profiles()))
    assert len(set(h for _,_,h in shapes))==35
    print('dimension  e   frequencies at -7,-3,1,5,9')
    for r,e,h in shapes:
        j,b,c,g,k = h
        assert j+c+g == 144+48*e+3*j
        print(r, e,h)
    print('Distinct histograms',len(set(h for _,_,h in shapes)))
    edges = [minimum_edges(s) for s in (0,1)]
    assert edges == [9,3]
    print('Minimum numbers of odd pair intersections for s zero or nonzero',*edges)
