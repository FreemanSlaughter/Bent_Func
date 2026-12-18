"""Exact verification of both CCZ examples. Requires Python 3.10+, standard library."""
from collections import Counter
from itertools import product


def require(test, message):
    if not test:
        raise AssertionError(message)


def F4(a, b, c, t):
    s = t ^ (a & b)
    return s, s & a, s & b, s & c


def G4(a, b, c, s):
    return s ^ (a & b), s & a, s & b, s & c


def F6(a, b, c, d, z, t):
    s = t ^ (a & b) ^ (c & d)
    return s, z & s


def G6(a, b, c, d, z, s):
    return s ^ (a & b) ^ (c & d), z & s


def pack(bits):
    """The i-th bit is the value on the i-th input in lexicographic order."""
    return sum(v << i for i, v in enumerate(bits))


def tables(n, domain):
    for coeff in product((0, 1), repeat=n+1):
        yield pack((sum(a*b for a, b in zip(coeff, u)) + coeff[n]) % 2 for u in domain)


def check(n, m, F, G, expected):
    domain = list(product((0, 1), repeat=n))

    def swap(p):
        return p[:n-1] + (p[n], p[n-1]) + p[n+1:]

    require(all(swap(swap(p)) == p for p in product((0, 1), repeat=n+m)), "involution")
    require({swap(x + F(*x)) for x in domain} == {x + G(*x) for x in domain}, "graphs")
    print(f"({n},{m}): swap checked on {2**(n+m)} points, graph image verified")
    rows = list(tables(n, domain))
    require(len(set(rows)) == 2**(n+1), "affine rows")

    for func, minimum in zip((F, G), expected):
        values = [func(*x) for x in domain]
        # XOR locates differing bits, OR counts each differing input just once.
        mismatches = [[pack(column) ^ row for row in rows] for column in zip(*values)]
        if m == 4:
            distances = Counter((a | b | c | d).bit_count()
                                for a, b, c, d in product(*mismatches))
        else:
            distances = Counter((a | b).bit_count() for a, b in product(*mismatches))
        require(sum(distances.values()) == 2**(m*(n+1)), "all affine maps")
        require(min(distances) == minimum, "minimum distance")
        witness = [(0,)*m if func is F else (x[-1],) + (0,)*(m-1) for x in domain]
        require(sum(y != w for y, w in zip(values, witness)) == minimum, "witness")
        print(f"{func.__name__}: {sum(distances.values())} maps, distance {minimum}, "
              f"agreement {2**n-minimum}, nearest maps {distances[minimum]}")
        print("  Distance -> number of maps:", dict(sorted(distances.items())))


def walsh_check():
    # Direct Walsh sums for G6 + (s,0), ordered as h, zs, h+zs.
    domain = list(product((0, 1), repeat=6))
    rows = list(tables(6, domain))[::2]  # last coefficient (constant) is zero
    h = pack((a & b) ^ (c & d) for a, b, c, d, z, s in domain)
    zs = pack(z & s for a, b, c, d, z, s in domain)
    peaks = [max(abs(64 - 2 * (v ^ l).bit_count()) for l in rows) for v in (h, zs, h ^ zs)]
    require(peaks == [16, 32, 8], "Walsh maxima")
    print("Maximum absolute Walsh coefficients of h, zs, h+zs:", peaks)


if __name__ == "__main__":
    check(4, 4, F4, G4, (8, 9))
    check(6, 2, F6, G6, (32, 34))
    walsh_check()
