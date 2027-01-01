"""Finite part of the splitting argument. Run with assertions enabled."""
import itertools
l = [x for x in range(1024) if x.bit_count() <= 4]
rows = [sum((1 << j for j, y in enumerate(l) if x & y == y)) for x in range(1024)]

def rref(R):
    bas = {}
    for x in R:
        while x and (i := x.bit_length()) in bas:
            x ^= bas[i]
        if x:
            bas[x.bit_length()] = x
    return bas
sym = lambda x: x.bit_count() not in (3, 4, 5, 6)

def partitions(n, k, a=12):
    if k == 1:
        if 0 < n <= a:
            yield (n,)
    else:
        for i in range(min(n - k + 1, a), 0, -1):
            for p in partitions(n - i, k - 1, i):
                yield ((i,) + p)

def reps(p):
    d = {}
    for x in range(1024):
        y = x | x.bit_count() % 2 << 10 | 2048
        a = tuple(((y >> sum(p[:i]) & (1 << b) - 1).bit_count() for i, b in enumerate(p)))
        a = min(a, tuple((u - v for u, v in zip(p, a))))
        d.setdefault(a, []).append(x)
    bas = rref([rows[x] ^ rows[l[0]] for l in d.values() for x in l[1:]])
    return (d, bas)

def rep(x):
    y = x | x.bit_count() % 2 << 10 | 2048
    return y if y.bit_count() <= 5 else y ^ 4095

def possible(i, j, h):
    return [x for x in range(1024) if rep(x).bit_count() == 5 and rep(x) & h in (0, h) and ((rep(x) & (1 << i | 1 << j)).bit_count() == 1)]

def extend(p, more=()):
    """All invariant quartics vanishing on the specified additional positions."""
    d, bas = reps(p)
    bas = rref(list(bas.values()) + [rows[x] for x in more])
    null = []
    for i in range(1, len(l) + 1):
        if i in bas:
            continue
        v = 1 << i - 1
        for j, x in sorted(bas.items()):
            if (x & v).bit_count() & 1:
                v |= 1 << j - 1
        assert all(((x & v).bit_count() % 2 == 0 for x in bas.values()))
        null.append(sum((1 << x for x in range(1024) if (rows[x] & v).bit_count() & 1)))
    return (d, null)
middle = sum((1 << x for x in range(1024) if rep(x).bit_count() == 5))
assert middle == sum((1 << x for x in range(1024) if not sym(x)))

def pivot(null, points):
    """Systematic generator and kernel on the ordered list of points."""
    piv = []
    aux = list(null)
    for i in points:
        j = next((x for x in aux if x >> i & 1), 0)
        if j:
            aux.remove(j)
            aux = [x ^ j if x >> i & 1 else x for x in aux]
            piv = [(k, x ^ j if x >> i & 1 else x) for k, x in piv]
            piv.append((i, j))
    return (piv, aux)

def span(aux):
    res = [0]
    for x in aux:
        res.extend([u ^ x for u in res])
    return res

def test(x):
    a = x.bit_count()
    c = (x ^ (middle ^ (1 << 1024) - 1)).bit_count()
    assert not (128 <= a <= 168 and 128 <= c <= 156 and (268 <= a + c <= 296)), (a, c, x)

def four_symmetric():
    d, null = extend((4,) + (1,) * 8)
    co = [s for s in d.values() if rep(s[0]).bit_count() == 5 and rep(s[0]) & 15 not in (0, 15)]
    piv, aux = pivot(null, [s[0] for s in co])
    assert min(map(len, co)) == 4
    print('split', len(co), len(piv), len(aux))
    mm = sum((1 << s[0] for s in co))
    synd = {i: 1 << i ^ x & mm for i, x in piv}
    vect = dict(piv)
    for s in co:
        i = s[0]
        if i not in synd:
            synd[i] = 1 << i
            vect[i] = 0
    # Match pairs of subsets of size at most two by syndrome.
    groups = {}
    for k in range(3):
        for ss in itertools.combinations(synd, k):
            sig = vec = 0
            for v in ss:
                sig ^= synd[v]
                vec ^= vect[v]
            groups.setdefault(sig, []).append(vec)
    valid = set()
    for g in groups.values():
        for v in g:
            for z in g:
                valid.add(v ^ z)
    print('valid', len(valid))
    for v in valid:
        if (v & middle & sum((sum((1 << x for x in s)) for s in co))).bit_count() > 16:
            continue
        for z in span(aux):
            test(v ^ z)

def two_cuts():
    seen = set()
    for hl in itertools.combinations(range(2, 12), 4):
        h = sum((1 << i for i in hl))
        tag = ((h & 12).bit_count(), (h & 48).bit_count())
        if tag in seen:
            continue
        seen.add(tag)
        allowed = set(possible(4, 5, 15) + possible(0, 1, h))
        d, null = extend((1,) * 12, [x for x in range(1024) if rep(x).bit_count() == 5 and x not in allowed])
        print(tag, len(allowed), len(null))
        for v in span(null):
            test(v)

def four_blocks():
    for p in partitions(12, 4):
        d, null = extend(p)
        co = sorted([s for s in d.values() if rep(s[0]).bit_count() == 5], key=len, reverse=True)
        piv, aux = pivot(null, [s[0] for s in co])
        sizes = {s[0]: len(s) for s in co}
        assert aux == [middle ^ (1 << 1024) - 1]
        print('high', p, len(piv), len(aux))

        def f(j, cost, v):
            if cost > 32:
                return
            if j == len(piv):
                for z in span(aux):
                    test(v ^ z)
                return
            i, x = piv[j]
            f(j + 1, cost, v)
            f(j + 1, cost + sizes[i], v ^ x)
        f(0, 0, 0)
four_symmetric()
two_cuts()
four_blocks()
print("No symmetric splitting in the required weight ranges.")
