"""Reconstruct the prior draft's 19 undistinguished models in generator order."""
from itertools import combinations
from functools import reduce
from operator import xor
from models16 import q, points, models

def survives(E):
    scores = [sum(1-2*q(x^u) for x in E) for u in range(1024)]
    if sum(sorted(scores)[-32:]) < 224:
        return False
    d = reduce(xor, (e for e in E if q(e)), 0)
    for plane in combinations(E,4):
        if reduce(xor,plane) or sum(map(q,plane))%2 == 0:
            continue
        syndrome = reduce(xor, (e^d for e in E if sum(q(e^d^x) for x in plane)==3), 0)
        if not syndrome:
            return False
    return True

def configs():
    index = 0
    for size in (6,10):
        for labels,_ in models(size):
            if labels is None:
                continue
            E = points(labels)
            if survives(E):
                yield index,labels,E
                index += 1
        assert index == (6 if size == 6 else 19)

if __name__ == '__main__':
    for index,labels,E in configs():
        print(index, ''.join(format(i,'x') for i in labels), *E)
