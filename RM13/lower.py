"""Check two 13-variable examples using Python 3.10+ and the standard library.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter

# The RM(1,11) representatives word1000.hex and word1000-alt.hex, in that order.
# Bit x from the right is f(x), with x starting at zero.
SEEDS = (
    (
        "4cdd540eedcf68330e1a98db5f327ba5f9f3d0f554c2980fd70ec286a4b79f69"
        "5432bd3f347da4c3686f77c23262e799af98eba4bb68a85532a40e68c2985401"
        "32bb7016b7f32a4d8ca4b0e7f526ed1b6f3f0eaf1c468ad17d4ae0682c7bf987"
        "c452dbcfc2eba235c89fdd923898bd635f58d794776454a932a40e68c2985401"
        "3258ddcf2c46ed4d5fa4db921c7b2a1bc8520e94f5f3f9d1c49fd768b7268a87"
        "7d3fb016c264bd356f4a70e77798a2638cbbe0af38eb54a932a40e68c2985401"
        "cd6788c05b3d84cc505b423dab48975a97cdf15ba03060f0ab90149712cd6796"
        "280c67f13d97183c06f1ab2444675b66f1223d0acd82abaab3e52f79cb9d57fe"
    ),
    (
        "b311f49e2103eab3cee5f881057621e509032f057ce6ba2f415ef279bc210979"
        "dc7a8103cb41aecbec0911d63e9d819d05da41b6116e5757b3e52f79cb9d57ff"
        "cd88751f84c06bcd8f5bb9425037485b6030f1a05dc79bf1144fe397ad129097"
        "d573180c3d28a73de90644d33b6724670ad982b5226dababb3e52f79cb9d57ff"
        "b3da1103bce621b305e581d67c21eae5ec7a2fb60503092fdc0941792176ba79"
        "4103f89ecb6e81cb095ef481119dae9dce11f2053e415757b3e52f79cb9d57ff"
        "4c26bbf35238b732f51ae72ca2ed94a4168cd04aaf3f6f0e2af97d867bc86468"
        "ebcf46e03492dbc29fb08abddd62589870771c5fc4d7a85432a40e68c2985400"
    ),
)


def split_distances(word, size):
    """Return d(word, a.x + b) in order of index 2*a+b."""
    if size == 1:
        return [word, 1 - word]
    half = size // 2
    left = split_distances(word & ((1 << half) - 1), half)
    right = split_distances(word >> half, half)
    return ([x + y for x, y in zip(left, right)]
            + [x + half - y for x, y in zip(left, right)])


def direct_distances(word, n):
    """Build all affine truth tables and count disagreements, two per slope."""
    size = 1 << n
    coordinates = [sum(1 << x for x in range(size) if (x >> j) & 1)
                   for j in range(n)]
    for a in range(size):
        linear = 0
        for j in range(n):
            if (a >> j) & 1:
                linear ^= coordinates[j]
        d = (word ^ linear).bit_count()
        yield d
        yield size - d


def balanced_directions(word, size):
    """Count nonzero h for which f(x+h)+f(x) takes both values equally often."""
    bits = [(word >> x) & 1 for x in range(size)]
    return sum(sum(bits[x] ^ bits[x ^ h] for x in range(size)) == size // 2
               for h in range(1, size))


def check():
    if not __debug__:
        raise SystemExit("Enable Python assertions to run the checks.")
    size = 1 << 11
    for label, seed, count in zip(("A", "B"), SEEDS, (696, 738)):
        assert len(seed) == size // 4
        f = int(seed, 16)
        d11 = split_distances(f, size)
        assert Counter(d11) == {1000: 1792, 1016: 256, 1032: 256, 1048: 1792}
        # Four blocks in increasing order of the two high input bits.
        g = (f | (f << size) | (f << (2 * size))
             | ((f ^ ((1 << size) - 1)) << (3 * size)))
        d13 = split_distances(g, 4 * size)
        assert d13 == list(direct_distances(g, 13))
        assert Counter(d13) == {size + 2 * d: 4 * m
                                for d, m in Counter(d11).items()}
        assert min(d13) == 4048
        z = balanced_directions(f, size)
        assert z == count
        print("Example", label)
        print("11 variables, distance and multiplicity", sorted(Counter(d11).items()))
        print("13 variables, distance and multiplicity", sorted(Counter(d13).items()))
        print("Balanced directions in 11 and 13 variables", z, z + 3 * size)


if __name__ == "__main__":
    check()
