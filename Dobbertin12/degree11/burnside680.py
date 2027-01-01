"""Independent phase count for the projected group of gen680.cpp.

Compute conjugacy classes using involutory generators, and apply Burnside's
lemma to the space of all quadratic parts modulo cubic contractions.
"""
from collections import deque
from itertools import combinations, product

assert __debug__


def units(n):
    return tuple(1 << i for i in range(n))


def triple_generators(k):
    e = units(6)
    yield e[3:] + e[:3]
    for i, j in product(range(3), repeat=2):
        if i == j:
            continue
        if i >= k:
            for b in (0, 3):
                t = list(e)
                t[b+i] ^= e[b+j]
                yield tuple(t)
        elif j < k:
            t = list(e)
            t[i] ^= e[j]
            t[j+3] ^= e[i+3]
            yield tuple(t)


def auxiliary_generators():
    # Symplectic transvections along the 15 nonzero vectors, then shears by u.
    e = units(5)
    for v in range(1, 16):
        dual = ((v & 5) << 1) | ((v & 10) >> 1)
        yield tuple(i ^ (dual if v & i else 0) for i in e)
    for i in range(4):
        t = list(e)
        t[i] ^= e[-1]
        yield tuple(t)


def coordinates(x):
    return [i for i in range(x.bit_length()) if (x >> i) & 1]


def classes(generators, order):
    # For each involution build the substitution on every covector.
    generators = list(generators)
    d = len(generators[0])
    tables = []
    for g in generators:
        tab = [0]
        for x in g:
            tab += [x ^ y for y in tab]
        assert all(tab[tab[i]] == i for i in range(1 << d))
        tables.append(tab)
    unseen = {units(d)}
    todo = deque(unseen)
    while todo:
        a = todo.popleft()
        for tab in tables:
            b = tuple(tab[i] for i in a)
            if b not in unseen:
                unseen.add(b)
                todo.append(b)
    assert len(unseen) == order
    rules = [[coordinates(x) for x in g] for g in generators]
    result = []
    while unseen:
        root = unseen.pop()
        todo.append(root)
        size = 0
        while todo:
            a = todo.popleft()
            size += 1
            for tab, rule in zip(tables, rules):
                c = []
                for row in rule:
                    x = 0
                    for j in row:
                        x ^= a[j]
                    c.append(tab[x])
                b = tuple(c)
                if b in unseen:
                    unseen.remove(b)
                    todo.append(b)
        result.append((root, size))
    assert sum(s for _, s in result) == order
    return result


pairs = list(combinations(range(11), 2))
unit = [[0]*11 for _ in range(11)]
for n, (i, j) in enumerate(pairs):
    unit[i][j] = unit[j][i] = 1 << n


def contractions(k):
    triples = [(0, 1, 2), (3, 4, 5), (6, 7, 10), (8, 9, 10)]
    triples += [(i, i+3, 10) for i in range(k)]
    c = [0]*11
    for i, j, l in triples:
        c[i] ^= unit[j][l]
        c[j] ^= unit[i][l]
        c[l] ^= unit[i][j]
    return c


def rank(rows):
    base = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i in base:
                x ^= base[i]
            else:
                base[i] = x
                break
    return len(base)


def image(basis, x):
    v = 0
    for i in coordinates(x):
        v ^= basis[i]
    return v


def fixed(a, c):
    # a acts on the 11 coordinates. Compute its action on all 55 pairs,
    # with no particular choice of normal form for the quotient.
    rows = [coordinates(x) for x in a]
    matrix = []
    for i, j in pairs:
        v = 0
        for s in rows[i]:
            for t in rows[j]:
                v ^= unit[s][t]
        matrix.append(v)
    assert rank(c + [image(matrix, x) for x in c]) == 11
    differences = [v ^ e for v, e in zip(matrix, units(55))]
    return 1 << (55 - rank(c + differences))


def main():
    zgroup = classes(auxiliary_generators(), 11520)
    for k, (order, expected) in enumerate([(56448, 66840), (1152, 2215742),
                                           (192, 11746768), (336, 6429676)]):
        c = contractions(k)
        assert rank(c) == 11
        xygroup = classes(triple_generators(k), order)
        total = 0
        for (a, m), (b, n) in product(xygroup, zgroup):
            total += m*n*fixed(a + tuple(x << 6 for x in b), c)
        count, remainder = divmod(total, order * 11520)
        print('rank', k, 'class counts', len(xygroup), len(zgroup),
              'phase orbits', count, flush=True)
        assert remainder == 0 and count == expected


if __name__ == '__main__':
    main()
