"""Generate the distinguished models in the order used by the checker."""
from models16 import dot, models, points

def points14(labels):
    # R^perp with last coordinate fixed at zero. The inner product
    # on this ten-dimensional space is symplectic.
    r, s = [sum(((x >> j) & 1) << i for i,x in enumerate(labels))
            for j in range(2)]
    vs = [v for v in range(1 << 13) if v.bit_count() % 2 == 0
          and not dot(v,r) and not dot(v,s)]
    assert len(vs) == 1024
    rows = []
    while len(vs) > 1:
        a = vs[1]
        b = next(v for v in vs if dot(v,a))
        rows.extend((a,b))
        vs = [v for v in vs if not dot(v,a) and not dot(v,b)]
    return [sum(((a >> i) & 1) << j for j,a in enumerate(rows))
            for i in range(14)]

def all_models():
    for sizes in [(1,3,3,7),(1,3,5,5),(3,3,3,5)]:
        labels = [i for i,n in enumerate(sizes) for _ in range(n)]
        E = points14(labels)
        for j,n in enumerate(sizes):
            if n not in sizes[:j]:
                yield E, sum(sizes[:j])
    for size in (6,10):
        for labels,reps in models(size):
            if labels is not None:
                E = points(labels)
                for i in reps:
                    yield E, i

if __name__ == '__main__':
    for index,(E,i) in enumerate(all_models(),1):
        assert len(set(E)) == len(E)
        assert 0 <= i < len(E)
        print(index,len(E),i,*E)
