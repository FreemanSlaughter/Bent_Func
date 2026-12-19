"""Classify every optimal replacement on a 128-point subspace.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from itertools import permutations
from lower import SEEDS


def walsh(a):
    a = list(a)
    d = 1
    while d < len(a):
        for b in range(0, len(a), 2*d):
            for i in range(b, b+d):
                a[i], a[i+d] = a[i]+a[i+d], a[i]-a[i+d]
        d *= 2
    return a


def signs(mask, n):
    return [1-2*((mask >> i) & 1) for i in range(n)]


def bent_masks():
    for mask in range(65536):
        w = walsh(signs(mask, 16))
        if max(map(abs, w)) == 4:
            yield mask


def balanced(w):
    return walsh(x*x for x in w).count(0)


def seeds11():
    def word(seed, d):
        f = signs(int(SEEDS[seed], 16), 2048)
        return [x if i & 63 else signs(d, 4)[i >> 9] for i, x in enumerate(f)]

    def R(x):
        u, v, w, s = x & 7, (x >> 3) & 7, (x >> 6) & 7, x >> 9
        return v + 8*(u ^ v) + 64*w + 512*(0, 2, 3, 1)[s]

    def J(x):
        return ((x ^ ((x >> 3) & 7)) & 511) + 512*(0, 1, 3, 2)[x >> 9]

    def K(x):
        return x ^ ((x & 56) << 3)

    def cycle(d):
        return (d & 1) + 2*((d >> 3) & 1) + 4*((d >> 1) & 3)

    def exchange(d):
        return 15 ^ ((d & 3) + 4*((d >> 3) & 1) + 8*((d >> 2) & 1))

    for seed in (0, 1):
        totals = []
        for d in (14, 1, 13, 11, 7, 2, 4, 8):
            f = word(seed, d)
            w = walsh(f)
            assert Counter(map(abs, w)) == {16: 256, 48: 1792}
            totals.append(balanced(w))
            r, j = word(seed, cycle(d)), word(1-seed, exchange(d))
            assert all(f[x] == r[R(x)] == -j[J(x)] for x in range(2048))
        print("Seed", "AB"[seed], "balanced for e,1,d,b,7,2,4,8", totals)
    f, g = word(0, 13), word(0, 2)
    assert all(f[x ^ 1536] == g[K(x)]*(-1)**(1+(x >> 9).bit_count())
               for x in range(2048))
    f = word(0, 14)
    assert all(f[x ^ 1536] == f[K(x)]*(-1)**(1+(x >> 9).bit_count())
               for x in range(2048))


def min_derivative_distance(seed):
    f = int(SEEDS[seed], 16)
    bits = [(f >> i) & 1 for i in range(2048)]
    linear = [0]
    for j in range(11):
        unit = sum(1 << i for i in range(2048) if (i >> j) & 1)
        linear += [x ^ unit for x in linear]
    best = 2048
    for h in range(1, 2048):
        d = f ^ sum(bits[i ^ h] << i for i in range(2048))
        for a in linear:
            n = (d ^ a).bit_count()
            best = min(best, n, 2048-n)
    return best


T = [1, 1, 1, -1]
BASE = 0x1eee


def check_seed(seed):
    f = signs(int(SEEDS[seed], 16), 2048)
    old = [f[i & 2047]*T[i >> 11] for i in range(8192)]
    B0 = signs(BASE, 16)
    assert all(old[i] == B0[i >> 9] for i in range(0, 8192, 64))
    W = walsh(v if i & 63 else 0 for i, v in enumerate(old))
    for i in range(0, 8192, 64):
        counts = Counter(W[i:i+64])
        if i & 448:
            assert set(counts) <= {-96, -32, 32, 96}
            assert counts[-96]*counts[96] == 30*31
        else:
            assert counts == {-64: 21, 0: 22, 64: 21}
    # Explicit example, without orbit reduction.
    g = [-v if i & 63 == 0 and (i >> 9) & 3 == i >> 11 else v
         for i, v in enumerate(old)]
    assert all(g[i] == signs(0x9acf, 16)[i >> 9] for i in range(0, 8192, 64))
    w = walsh(g)
    print("Seed", "AB"[seed], "explicit Walsh", sorted(Counter(w).items()),
          "balanced", balanced(w))


def orbit(mask):
    # Apply A4 x S4 to the 4 by 4 table of differences from the direct sum.
    D = mask ^ BASE
    return {BASE ^ sum(((D >> (s+4*t)) & 1) << (p[s]+4*q[t])
                       for s in range(4) for t in range(4))
            for p in permutations(range(4))
            if sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4)) % 2 == 0
            for q in permutations(range(4))}


def invariants(mask):
    f = signs(int(SEEDS[0], 16), 2048)
    B = signs(mask, 16)
    g = [v*T[t] if i & 63 else B[(i >> 9)+4*t]
         for t in range(4) for i, v in enumerate(f)]
    w = walsh(g)
    assert Counter(map(abs, w)) == {32: 1024, 96: 7168}
    total = balanced(w)
    slices = sorted(balanced(walsh(g[i:i+2048])) for i in range(0, 8192, 2048))
    n_aff = sum(all(B[r]*B[r ^ (h << 2)] == T[r >> 2]*T[(r >> 2) ^ h]
                    for r in range(16)) for h in (1, 2, 3))
    return n_aff, total, tuple(slices)


def main():
    if not __debug__:
        raise SystemExit("Enable assertions to run the checks.")
    seeds11()
    for seed in (0, 1):
        check_seed(seed)
    minimum = min_derivative_distance(0)
    print("Minimum nonzero derivative distance for A", minimum)
    assert 4*minimum - 256 > 128
    bents = set(bent_masks())
    assert len(bents) == 896
    print("Distances from the direct sum for A",
          sorted(Counter(8*(d ^ BASE).bit_count() for d in bents).items()))
    signatures = set()
    stats, sizes = Counter(), Counter()
    print("Mask Size Affine Balanced SliceCounts")
    while bents:
        d = min(bents)
        group = orbit(d)
        assert d in group <= bents
        bents -= group
        key = invariants(d)
        assert key[1:] not in signatures
        signatures.add(key[1:])
        stats[key[0]] += 1
        sizes[key[0]] += len(group)
        print(f"{d:04x}", len(group), *key)
    print("Classes by affine direction count", sorted(stats.items()))
    print("Words for A by affine direction count", sorted(sizes.items()))


if __name__ == "__main__":
    main()
