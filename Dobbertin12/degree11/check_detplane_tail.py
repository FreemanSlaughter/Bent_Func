"""Small sign sets and zero labels for detplane_tail.md (standard library)."""
from itertools import product

def dot(x, y):
    return (x & y).bit_count() & 1

def P(x):
    return int((x & 3) == 3)

def Q(x):
    return P(x) ^ P(x >> 2)

def truth(f):
    return sum(f(x) << x for x in range(64))

affine = [truth(lambda x: dot(x, i) ^ (i >> 6)) for i in range(128)]
p, q = truth(P), truth(Q)
t = q ^ affine[64]


def absolute_tables(points, n):
    # Global sign is irrelevant. Keep one of each complementary pair.
    for s in range(1 << (len(points) - 1)):
        yield [abs(sum(1 - 2 * (dot(x, a) ^ ((s >> i) & 1))
                       for i, x in enumerate(points))) for a in range(n)]


def first_sheet():
    points = [x | (P(x) << 4) | (v << 5) for x in range(4) for v in range(2)]
    return set(map(tuple, absolute_tables(points, 64)))


def second_sheet():
    points = [(x << 2) | (u << 4) | (P(x) << 5) for x in range(4) for u in range(2)]
    return set(map(tuple, absolute_tables(points, 64)))


def main():
    # At most 16 of the original 64 units can be lost at frequency zero.
    peak = max(sum(max(0, x + y - 8) for x, y in zip(a, b))
               for a, b in product(first_sheet(), second_sheet()))
    assert peak == 16
    # The six-point core of the other zero-frequency estimate.
    for a in range(32):
        core = [x for x in range(16) if Q(x) ^ dot(a, x) ^ (a >> 4)]
        if len(core) == 6:
            assert min(sum(dot(s, x) ^ (s >> 4) for x in core)
                       for s in range(1, 32)) >= 2

    slopes = [i for i in range(128) if i & 48 == 0]
    for first, second, third in [(0, q, p), (p, p ^ q, 0)]:
        labels = []
        for i, j, k in product(slopes, slopes, range(128)):
            x, y, z = first ^ affine[i], second ^ affine[j], third ^ affine[k]
            d = ((x | y | z) ^ t).bit_count()
            assert d >= 4
            if d < 10:
                assert (t & ~(x | y | z)) == 0
            if d < 8:
                assert d == 4
                labels.append((x, y, z))
        assert len(labels) == 6
        for x, y, z in labels:
            if first == 0:
                assert x == 0 and y == t
                delta = int((z & t).bit_count() == 28)
                label = z
            else:
                assert z == 0 and x ^ y == t
                if (x & t).bit_count() != 12:
                    assert (y & t).bit_count() == 12
                    continue  # swapped axes give one of the three checked words
                delta = 0
                label = x
            assert label ^ p in (affine[i] for i in slopes)
            zero = [u for u in range(16) if Q(u) and not ((label >> u) & 1)]
            active = [u for u in range(16) if not Q(u) and ((label >> u) & 1) == delta]
            assert len(zero) == 5 and len(active) == 7
            assert all(any(dot(a, u ^ zero[0]) for u in zero) for a in range(1, 16))
            assert max(map(sum, absolute_tables(active, 16))) == 36
    print("Clipped sum 16, six minimum label triples per tuple, seven-point peak 36.")


if __name__ == "__main__":
    main()
