"""Enumerate the possible sorted slice profiles allowed by the new inequalities."""
from itertools import combinations_with_replacement

def dot(c, t):
    return (c & t).bit_count() % 2

nonzero = range(1, 8)
for j in range(4):
    profiles = set()
    for v in nonzero:
        for surplus in combinations_with_replacement(nonzero, j):
            m = {c: 32 - 4*dot(c, v) + 4*surplus.count(c) for c in nonzero}
            k = {t: 8 - j - 4*(t == v) + 2*sum(dot(c, t) for c in surplus)
                 for t in nonzero}
            assert all(m[c] == sum(k[t] for t in nonzero if dot(c,t)) for c in nonzero)
            assert sum(k.values()) == j + 52
            profiles.add(tuple(sorted(k.values())))
    print('K =', j + 52, 'sorted profiles =', len(profiles))
    for profile in sorted(profiles):
        print(*profile)
