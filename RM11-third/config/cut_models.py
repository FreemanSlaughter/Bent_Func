"""Send the cut checker each model and verified permutations of its weight-three sites."""
import sys
from functools import reduce
from operator import xor

from base import configs
from models16 import permutations16, q

DEFAULT = [0,1,2,3,4,5,8,10,12,13,14,15,16,17,18]

def permutations(labels):
    for j in range(1,16):
        if labels[j] == labels[j-1]:
            p = list(range(16))
            p[j],p[j-1] = p[j-1],p[j]
            yield p
    for sym in permutations16():
        if sorted(sym[i] for i in labels) == labels:
            yield [labels.index(sym[i])+labels[:j].count(i) for j,i in enumerate(labels)]

def checked_actions(labels,E):
    d = reduce(xor,(x for x in E if q(x)),0)
    T = {e^d for e in E}
    rows = [sum(q(u^e) << j for j,e in enumerate(E)) for u in range(1024)]
    inverse = {r:u for u,r in enumerate(rows)}
    assert len(inverse) == 1024
    low = [u for u,r in enumerate(rows) if r.bit_count() == 3]
    actions = set()
    for p in permutations(labels):
        image = [inverse[sum(((r>>i)&1)<<j for j,i in enumerate(p))] for r in rows]
        assert len(set(image)) == 1024
        # Verify an affine bijection on sites and a matching bijection on frequencies.
        for u in range(1,1024):
            v = u & -u
            assert image[u] == image[u^v] ^ image[v] ^ image[0]
        assert {image[t] for t in T} == T
        b = image[E[p[0]]] ^ image[0] ^ E[0]
        assert {image[e]^image[0]^b for e in E} == set(E)
        assert all(q(image[u]^b) == q(u) for u in range(1024))
        actions.add(tuple(low.index(image[u]) for u in low))
    return sorted(actions)

if __name__ == '__main__':
    requested = list(map(int,sys.argv[1:])) if sys.argv[1:] else DEFAULT
    catalog = {i:(l,E) for i,l,E in configs()}
    print(len(requested))
    for i in requested:
        labels,E = catalog[i]
        actions = checked_actions(labels,E)
        print(i,*E)
        print(len(actions),len(actions[0]))
        for p in actions:
            print(*p)
