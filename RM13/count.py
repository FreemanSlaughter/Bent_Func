"""Exact selector counts for three binary eleven-variable seeds. Python 3.10+.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from math import prod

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

N = 11
SIZE = 1 << N
BASIS = [1 << i for i in range(N)]
ORDER = [9, 10, 6, 0, 3, 1, 4, 2, 5, 7, 8]
GL = prod(SIZE - v for v in BASIS)


def table(images):
    """All values of a binary linear map given its columns."""
    values = [0]
    for v in images:
        values += [x ^ v for x in values]
    return values


def signature(bits):
    """Remove the unique affine table agreeing at zero and all units."""
    line = table([bits[0] ^ bits[v] for v in BASIS])
    return bytes(x ^ y ^ bits[0] for x, y in zip(bits, line))


def stabilizer(word, expected_balanced):
    f = [(word >> i) & 1 for i in range(SIZE)]
    translations = {signature([f[x ^ b] for x in range(SIZE)]) for b in range(SIZE)}
    assert len(translations) == SIZE  # no nonzero affine derivative

    sign = [1 - 2 * x for x in f]
    walsh = sign.copy()
    for step in BASIS:
        for i in range(SIZE):
            if i & step:
                a, b = walsh[i ^ step], walsh[i]
                walsh[i ^ step], walsh[i] = a + b, a - b
    assert Counter(map(abs, walsh)) == {16: 256, 48: 1792}
    c = [abs(sum(s * sign[x ^ d] for x, s in enumerate(sign))) for d in range(SIZE)]
    assert c.count(SIZE) == 1 and c.count(0) == expected_balanced
    labels = {}
    color = []
    for d in range(SIZE):
        counts = Counter((v, c[x ^ d]) for x, v in enumerate(c))
        label = c[d], tuple(sorted(counts.items()))
        color.append(labels.setdefault(label, len(labels)))
    source = table([1 << i for i in ORDER])
    targets = [[y for y in range(SIZE) if color[y] == color[1 << i]] for i in ORDER]
    stages = [0] * (N + 1)
    group = []

    def extend(k, images, columns):
        stages[k] += 1
        if k == N:
            linear = table([columns[ORDER.index(i)] for i in range(N)])
            assert len(set(linear)) == SIZE
            if signature([f[y] for y in linear]) in translations:
                group.append(linear)
            return
        for v in targets[k]:
            if all(color[y ^ v] == color[source[len(images) + j]]
                   for j, y in enumerate(images)):
                extend(k + 1, images + [y ^ v for y in images], columns + [v])

    extend(0, [0], [])
    expected = ([1, 1, 2, 14, 14, 14, 42, 42, 42, 42, 42, 42] if expected_balanced == 591
                else [1, 3, 6, 42, 84, 168, 504, 504, 252, 252, 252, 252])
    assert stages == expected
    assert len(group) == expected[-1]
    return group


def degree(poly):
    return poly.bit_length() - 1


def remainder(poly, divisor):
    while degree(poly) >= degree(divisor):
        poly ^= divisor << (degree(poly) - degree(divisor))
    return poly


def factors():
    # Irreducibles with nonzero constant term. Degree <=6 suffices, as
    # checked by total primary dimension for every matrix classified.
    result = []
    for p in range(3, 128, 2):
        if all(remainder(p, q) for q in result):
            result.append(p)
    return result


FACTORS = factors()


def nullity(columns):
    pivots = {}
    for v in columns:
        while v:
            i = degree(v)
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return N - len(pivots)


def transpose_partition(part):
    return tuple(sum(v >= j for v in part) for j in range(1, max(part) + 1))


def matrix_type(A):
    """Primary partitions recovered from successive nullities of p(A)^j."""
    result = []
    total = 0
    for p in FACTORS:
        def evaluate(v):
            y = v
            for j in reversed(range(degree(p))):
                y = A[y] ^ (v if p >> j & 1 else 0)
            return y

        columns = BASIS
        height = 0
        increments = []
        while True:
            columns = [evaluate(v) for v in columns]
            new = nullity(columns)
            if new == height:
                break
            assert new > height and (new - height) % degree(p) == 0
            increments.append((new - height) // degree(p))
            height = new
        if increments:
            assert increments == sorted(increments, reverse=True)
            result.append((p, transpose_partition(increments)))
            total += height
        if total == N:
            break
    assert total == N
    return tuple(result)


def primary_order(p, part):
    q = 1 << degree(p)
    dim = sum(h * h for h in transpose_partition(part))
    sizes = Counter(part).values()
    return (q ** (dim - sum(k*k for k in sizes))
            * prod(q**k - q**j for k in sizes for j in range(k)))


def centralizer(T):
    return prod(primary_order(p, part) for p, part in T)


def partitions(n, cap):
    if not n:
        yield ()
    for k in range(min(n, cap), 0, -1):
        for tail in partitions(n-k, k):
            yield (k,) + tail


def squared(part):
    return tuple(sorted((j for k in part for j in ((k+1)//2, k//2) if j), reverse=True))


def exact_div(a, b):
    ans, r = divmod(a, b)
    assert not r
    return ans


def roots(T):
    count = 1
    for p, target in T:
        order = primary_order(p, target)
        count *= sum(exact_div(order, primary_order(p, source))
                     for source in partitions(sum(target), sum(target))
                     if squared(source) == target)
    return count


def ordered(F, G):
    return exact_div(sum(F[T] * G[T] * centralizer(T) for T in F),
                     F.total() * G.total())


def same(F):
    fixed = exact_div(sum(F[T] * roots(T) for T in F), F.total())
    double = ordered(F, F)
    answer = exact_div(double + fixed, 2)
    print("Ordered", double, "self-inverse", fixed, "unordered", answer)
    return answer


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    # On the 32 inputs with zero low six bits, replace the old value
    # by bit x//512 of the mask 0xd. These two bits index a bent function.
    f, g = [int(seed, 16) for seed in SEEDS]
    h = sum((((f >> x) if x & 63 else (0xd >> (x >> 9))) & 1) << x
            for x in range(SIZE))
    F, G, H = [Counter(map(matrix_type, stabilizer(word, bal)))
               for word, bal in zip((f, g, h), (696, 738, 591))]
    assert F == G
    assert centralizer(((3, (1,) * N),)) == GL
    print("GL order", GL)
    print("F G H centralizer square_roots primary_type")
    for T in sorted(set(F) | set(G) | set(H)):
        print(F[T], G[T], H[T], centralizer(T), roots(T), T)
    mixed = ordered(F, G) + ordered(F, H) + ordered(G, H)
    print("Mixed FG FH GH", ordered(F, G), ordered(F, H), ordered(G, H))
    total = mixed + same(F) + same(G) + same(H)
    print("Total classes including three direct sums", total)


if __name__ == "__main__":
    main()
