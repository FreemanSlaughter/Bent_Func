"""Verify every archived orbit mask using full 2048-point transforms."""
from itertools import product
from pathlib import Path

def mul(x, power, dim, poly):
    for _ in range(power):
        x <<= 1
        if x >> dim:
            x ^= poly
    return x

def images(mode, x):
    if mode < 5:
        types = ('00001', '00011', '00012', '00112', '00123')[mode]
        columns = [(1,0), (0,1), (1,1), (1,2)]
        for h in product(range(3), repeat=5):
            if any(sum(columns[int(t)][j] * v for t, v in zip(types, h)) % 3
                   for j in (0,1)):
                continue
            yield (x & 1024) + sum(mul((x >> (2*i)) & 3, v, 2, 7) << (2*i)
                                    for i, v in enumerate(h))
        return
    if mode <= 8:
        blocks = [(6,3),(3,1 if mode % 2 else 6),(2,int(mode >= 7))]
    elif mode <= 12:
        blocks = [(4,1),(4,1 if mode % 2 else 7),(2,int(mode >= 11))]
    else:
        blocks = [(6,7),(2,int(mode >= 14)),(2,int(mode >= 15))]
    y, p = 0, 0
    for dim, e in blocks:
        v = (x >> p) % (1 << dim)
        y += mul(v, e, dim, (1 << dim) + 3) << p
        p += dim
    yield y + ((x >> p) << p)

def transform(v):
    h = 1
    while h < len(v):
        for i in range(len(v)):
            if not i & h:
                v[i], v[i+h] = v[i]+v[i+h], v[i]-v[i+h]
        h *= 2

records = Path(__file__).with_name('search.txt').read_text().splitlines()
assert len(records) == 16
for mode, line in enumerate(records):
    g, n, count, peak, loss, mask = line.split()
    assert int(g) == mode and int(count) == 50_000_000
    signs = [0] * 2048
    j = 0
    for x in range(2048):
        if signs[x]:
            continue
        val = 1 - 2*int(mask[j])
        j += 1
        signs[x] = val
        queue = [x]
        for v in queue:
            for y in images(mode, v):
                if not signs[y]:
                    signs[y] = val
                    queue.append(y)
                assert signs[y] == val
        assert len(queue) in (1,3,7,9,15,21,27,5)
    assert j == int(n) == len(mask)
    transform(signs)
    assert max(map(abs, signs)) == int(peak)
    print(mode, j, peak, 1024 - int(peak)//2)
