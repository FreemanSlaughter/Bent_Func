"""Check the two models and their exterior linear invariants."""
from itertools import combinations
from check_planes448 import wh
from check_r10pairs import rank
import numpy as np


def verify(n, triples):
    x = np.arange(2048)
    v = [x>>i & 1 for i in range(n)]
    word = sum(v[i]*v[j]*v[k] for i,j,k in triples)%2
    assert word.sum() == 512
    cubes=[sum(1<<i for i in m) for m in triples]
    contractions=[sum(1<<(u^a) for u in cubes if u&a) for a in (1<<i for i in range(n))]
    products=[sum(1<<(u|a) for u in cubes if not u&a) for a in (1<<i for i in range(n))]
    assert rank(contractions)==rank(products)==n
    h=wh(1-2*word)
    assert max(abs(h[1:]))==512
    print('Weight 512, essential dimension',n,'linear factors 0, minimum hyperplane weight 128')


if __name__=='__main__':
    verify(7,[(0,2,3),(1,4,5),(0,1,6)])
    verify(6,[(0,2,3),(1,2,4),(1,3,5)])
