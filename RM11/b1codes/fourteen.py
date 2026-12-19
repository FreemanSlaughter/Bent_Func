"""Exact counts in the three fourteen-point models."""
from collections import Counter

def dot(a, b):
    return (a & b).bit_count() % 2

def q(x):
    return ((x & (x >> 1)) & 341).bit_count() % 2

def check(lengths):
    labels = [i for i, size in enumerate(lengths) for _ in range(size)]
    r, s = [sum(((label >> j) & 1) << i for i, label in enumerate(labels))
            for j in range(2)]
    space = [v for v in range(1 << 13) if v.bit_count() % 2 == 0
             and not dot(v, r) and not dot(v, s)]
    assert len(space) == 1024
    rows = []
    while len(space) > 1:
        a = space[1]
        b = next(v for v in space if dot(v, a))
        rows.extend((a, b))
        space = [v for v in space if not dot(v, a) and not dot(v, b)]
    assert len(rows) == 10
    points = [sum(((a >> i) & 1) << j for j, a in enumerate(rows))
              for i in range(14)]
    assert len(set(points)) == 14
    d = 0
    for e in points:
        if q(e):
            d ^= e
    print(lengths, "q(d)", q(d))
    if lengths[0] == 1:
        values = [sum((3 if i == 0 else 1) * (-1)**q(e ^ u)
                      for i, e in enumerate(points)) for u in range(1024)]
        print(sorted(Counter(values).items()), "top 32", sum(sorted(values)[-32:]))
        assert sum(sorted(values)[-32:]) < 224
        weights = ([1,-1] if lengths[1:] == (3,3,7) else [-1,-3]) + [1]*12
        values = [sum(weights[i] * (-1)**q(e ^ u)
                      for i, e in enumerate(points)) for u in range(1024)]
        bound = sum(sorted(values)[-32:])
        needed = 14*sum(weights) - 40*weights[1]
        print("13 in a size-three class", bound, "needed", needed)
        assert bound < needed
    else:
        assert q(d) == 0

for sizes in [(1,3,3,7), (1,3,5,5), (3,3,3,5)]:
    check(sizes)
