"""Check all undistinguished sixteen-point models by top sums and plane syndromes."""
from itertools import combinations
from functools import reduce
from operator import xor
from models16 import q, models, points

def plane_test(E):
    d = reduce(xor, (e for e in E if q(e)), 0)
    for block in combinations(E,4):
        if reduce(xor,block) or sum(map(q,block))%2 == 0:
            continue
        translated = [e^d for e in E]
        syndrome = reduce(xor, (v for v in translated
                           if sum(q(v^x) for x in block) == 3), 0)
        if syndrome == 0:
            return True
    return False

def weighted_test(E):
    scores = [sum(1-2*q(x^v) for x in E) for v in range(1024)]
    return sum(sorted(scores)[-32:]) < 14*16

for size in (6,10):
    counts = [0]*4
    for labels,_ in models(size):
        if labels is None: continue
        E = points(labels)
        s = plane_test(E)
        w = weighted_test(E)
        counts[s+2*w] += 1
    print(size, "neither, plane only, sum only, both", counts)
    assert counts == ([6,18,2,4] if size==6 else [13,0,0,0])
