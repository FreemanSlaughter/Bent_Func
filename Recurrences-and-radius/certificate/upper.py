"""Check all upper-bound examples directly by evaluating their moments."""
from itertools import combinations
from pathlib import Path
from collections import Counter
from sieve import E,T
from operator import xor
from functools import reduce

def parity_set(points):
    return {p for p, n in Counter(points).items() if n%2}

def moments(points):
    assert all(0 <= p < 512 for p in points)
    assert len(points)%2 == 0
    for i in range(9):
        assert sum(p>>i & 1 for p in points)%2 == 0
    for i,j in combinations(range(9),2):
        assert sum((p>>i)&(p>>j)&1 for p in points)%2 == 0
    return {100*(i+1)+10*(j+1)+k+1 for i,j,k in combinations(range(9),3)
            if sum((p>>i)&(p>>j)&(p>>k)&1 for p in points)%2}

def check():
    parent = Path(__file__).parent
    forms = {}
    for line in (parent/'orbits.txt').read_text().splitlines():
        index = int(line.split()[0])
        forms[index] = set(map(int,line.split('+')[1:]))
    given = {}
    for line in (parent/'witnesses.txt').read_text().splitlines():
        index,*points = map(int,line.split())
        given[index] = parity_set(points)
    assert sorted(given) == sorted(forms) == list(range(1,350))
    for index,points in given.items():
        assert len(points) <= 32
        assert moments(points) == forms[index]
    print('All 349 forms have witnesses of weight at most 32.')

    rows = [8,461,237,323,270,92,1,178,226]
    def change(x):
        return sum(((x&r).bit_count()%2)<<i for i,r in enumerate(rows))
    assert len({change(i) for i in range(512)}) == 512
    S = {change(i) for i in given[301]}
    assert len(S) == 32
    assert moments(S) == {147,159,168,249,258,267,269,348,357,359,368,369,789}
    # Compare with the mixed targets used by the lower-bound proof.
    assert [reduce(xor,(E[x%64] for x in S if (x>>i)&1),0) for i in (6,7,8)] == T
    print('Class 301 after the stated change of coordinates:', sorted(S))

if __name__=='__main__':
    check()
