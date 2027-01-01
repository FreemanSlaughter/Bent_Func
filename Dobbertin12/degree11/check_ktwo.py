"""Signed Walsh estimates for a minimum rank-two K at weight 1024."""
from fractions import Fraction
from itertools import combinations_with_replacement


def margins(code):
    j, y = (60, 8) if code == 31 else (66, 4)
    for e in range(3*y, 193, 2):
        d = 192-2*e
        r0 = (2*e) % 8
        r1 = r0 ^ (4 if code == 31 else 0)
        z = 128 if r1 == 4 else 160
        cost = 56*j+896+28*e+24*y+z
        if cost > 6256:
            continue
        u, v = 8+r0, 8+r1
        mean0 = (d + Fraction(256*192-d*d+255*u*(u+8), 2*u+8))/256
        mean1 = Fraction(192+v*(v+8), 2*v+8)
        gain = min(1728+36*e, 128*(mean0+mean1))
        slack = 6256-cost-max(0, 3456-gain)
        if slack >= 0:
            yield e, slack


m31, m41 = dict(margins(31)), dict(margins(41))
assert max(m31) == 54 and max(m31.values()) == 272
assert m41 == {38: 16, 40: 0, 42: 48, 46: 42}
print('Type 31, e through', max(m31), 'with maximum margin', max(m31.values()))
print('Type 41, margins', {e: int(m) for e, m in m41.items()})


def mono(u):
    return sum(1 << x for x in range(64) if x & u == u)


Q = mono(3) ^ mono(12) ^ mono(48)
C = mono(15) ^ mono(51) ^ mono(60)
assert Q.bit_count() == 28
basis = {}
for i in range(64):
    if i.bit_count() > 3:
        continue
    f = mono(i)
    while (p := (f & ~Q).bit_length()) in basis:
        f ^= basis[p]
    if p:
        basis[p] = f
assert len(basis) == 35
f = C ^ 1
while (p := (f & ~Q).bit_length()) in basis:
    f ^= basis[p]
assert not p
# Put back the singleton, then vary all quadratic terms.
words = [f ^ 1]
for i in range(64):
    if i.bit_count() == 2:
        words += [g ^ mono(i) for g in words]
assert len(words) == 32768
chars = [sum(1 << x for x in range(64) if (x & u).bit_count() % 2)
         for u in range(64)]


def magnitudes(g):
    return [abs(64-2*(g ^ c).bit_count()) for c in chars]


def gain(t, a, b, c, p):
    ans = 0
    for i in (0, 1):
        s, v = t[i], t[i ^ p]
        for x in range(64):
            r0, r1, r2 = s[x ^ a], s[x ^ b], v[x ^ c]
            ans += max(2*max(r0, r1, r2), r0+r1+r2)
    return ans


tested = 0
best = 10000
for g in words:
    t = [magnitudes(g), magnitudes(g ^ Q)]
    w = [[32-x//2 for x in row] for row in t]
    lo = list(map(min, w))
    if lo[0]*2+min(lo) > 54:
        continue
    candidates = [i for i, x in enumerate(w[0]) if x+lo[0]+min(lo) <= 54]
    for a, b in combinations_with_replacement(candidates, 2):
        d = w[0][a]+w[0][b]
        for p in (0, 1):
            if d+lo[p] > 54:
                continue
            for c in range(64):
                e = d+w[p][c]
                if e <= 54:
                    tested += 1
                    cost = 56*60+896+28*e+24*8+128+3456-gain(t, a, b, c, p)
                    best = min(best, cost)
print('Type 31, tested', tested, 'triples, minimum price', best)
assert tested == 6653 and best == 6736 and best > 6256
