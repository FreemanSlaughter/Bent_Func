"""Direct dot products for both complete families, without using the other scripts.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def linear(n):
    forms = [0]
    for j in range(n):
        coord = sum(1 << x for x in range(1 << n) if x & (1 << j))
        forms += [v ^ coord for v in forms]
    return forms


def sign(word, i):
    return 1 - 2 * (word >> i & 1)


def row(i):
    return i >> 6 & 7


def dot(values, forms):
    """Character sums of a sparse integer table grouped by value."""
    groups = {}
    for i, z in values.items():
        groups[z] = groups.get(z, 0) | (1 << i)
    return [sum(z * (u.bit_count() - 2 * (u & c).bit_count())
                for z, u in groups.items()) for c in forms]


def local_data(f, forms):
    w = [2048 - 2 * (c ^ f).bit_count() for c in forms]
    assert Counter(map(abs, w)) == {48: 1792, 16: 256}
    small = {i: 1 for i, v in enumerate(w) if abs(v) == 16}
    large = {i: v // 48 for i, v in enumerate(w) if abs(v) == 48}
    y = dot(small, forms)
    assert (y[0], y[64:512:64]) == (256, [160] * 7)
    assert max(abs(v) for i, v in enumerate(y) if i not in range(0, 512, 64)) == 32
    assert Counter(map(row, small)) == {0: 172, **{j: 12 for j in range(1, 8)}}
    planes = []
    for j in range(1, 8):
        points = [i for i in small if row(i) == j]
        span = {0}
        for x in points:
            span |= {v ^ x ^ points[0] for v in span}
        assert len(span) == 16
        planes.append(span)
    assert all(a & b == {0} for a, b in combinations(planes, 2))

    def signed(values):
        return [v * sign(f, i) for i, v in enumerate(dot(values, forms))]

    rows = [{i: v for i, v in large.items() if row(i) == j} for j in range(1, 8)]
    outside = {i: v for i, v in large.items() if row(i)}
    weighted = {i: v * (3 if row(i) else 1) for i, v in large.items()}
    witness = {}
    for k in range(32):
        if k % 8:
            block = [i for i in large if i // 64 == k]
            assert len(block) == 61
            for i in block:
                witness[i] = sum(large[i] - large[j] for j in block)
    sv = signed(witness)
    assert sv[::64] == [0] * 32
    return (48 * max(signed(large)), max(max(map(abs, dot(a, forms))) for a in rows),
            max(map(abs, dot(outside, forms))), max(signed(weighted)),
            min(v for i, v in enumerate(sv) if i % 64))


def slice_balance(f):
    # Count balanced differences on 11 bits using direct translated bit strings.
    masks = linear(11)
    shifts = [f]
    for j in range(11):
        high = masks[1 << j]
        shifts += [((s & high) >> (1 << j)) | ((s << (1 << j)) & high)
                   for s in shifts]
    return sum((s ^ f).bit_count() == 1024 for s in shifts)


def family(suffix, masks, forms):
    original = int((ROOT / ("word4048" + suffix + ".hex")).read_text(), 16)
    full = (1 << 2048) - 1
    f = original & full
    assert original == f + (f << 2048) + (f << 4096) + ((f ^ full) << 6144)
    data = local_data(f, linear(11))
    print("Local extrema", data)
    assert data == ((2688, 34, 54, 156, 1568) if suffix else (2496, 34, 54, 152, 1568))

    core = sum(1 << i for i in range(0, 8192, 64))
    outside = ((1 << 8192) - 1) ^ core
    assert all(sign(original, i) == sign(0x1eee, i // 512) for i in range(0, 8192, 64))
    punctured = [8064 - 2 * ((original ^ c) & outside).bit_count() for c in forms]
    for j in range(0, 8192, 64):
        hist = Counter(punctured[j:j+64])
        if row(j):
            assert hist[96] and hist[-96] and set(map(abs, hist)) == {32, 96}
        else:
            assert hist == {-64: 21, 0: 22, 64: 21}

    # Replace the entire subspace. Compute the 16 possible slice counts once.
    strips = [sum(1 << (512*j + 64*k) for k in range(8)) for j in range(16)]
    replacement = [sum(strips[j] for j in range(4) if m >> j & 1) for m in range(16)]
    balances = [slice_balance((f & ~core) | r) for r in replacement]
    classes = Counter()
    for m in masks:
        digits = [m >> (4*t) & 15 for t in range(4)]
        word = (original & outside) | sum(replacement[x] << (2048*t)
                                         for t, x in enumerate(digits))
        assert (word ^ original).bit_count() == 8 * (m ^ 0x1eee).bit_count()
        peaks = [abs(8192 - 2 * (word ^ c).bit_count()) for c in forms]
        assert Counter(peaks) == {32: 1024, 96: 7168}
        # W^2 = 9216 - 8192 [abs(W)=32]. For h != 0, the derivative
        # is balanced exactly when the small set splits evenly under h.
        small = sum(1 << i for i, v in enumerate(peaks) if v == 32)
        balanced = sum((c & small).bit_count() == 512 for c in forms)
        affine = sum(all(sign(m ^ 0x1eee, j) == sign(m ^ 0x1eee, j ^ h)
                         for j in range(16)) for h in (4, 8, 12))
        # At t=3 the unchanged part is the complement of f. Complement
        # that whole slice back before looking up its balanced count.
        normalized = digits[:3] + [digits[3] ^ 15]
        slices = tuple(sorted(balances[x] for x in normalized))
        classes[(affine, balanced, slices)] += 1
    print("Full replacements tested", classes.total(), "distinct signatures", len(classes))
    return classes


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    c4 = linear(4)
    masks = [m for m in range(65536) if all((m ^ c).bit_count() in (6, 10) for c in c4)]
    distances = Counter(8 * (m ^ 0x1eee).bit_count() for m in masks)
    assert distances == {0: 1, 32: 60, 48: 192, 64: 390, 80: 192, 96: 60, 128: 1}
    print("Distances per family", sorted(distances.items()))
    near = [m for m in masks if 0 < (m ^ 0x1eee).bit_count() <= 6]
    listed = (ROOT / "nearby.txt").read_text().splitlines()[3:]
    assert [int(m, 16) for line in listed for m in line.split()] == near
    expected = {}
    hex_masks = {f"{m:04x}" for m in masks}
    for line in (ROOT / "switch.txt").read_text().splitlines():
        if " (" in line and line.split()[0] in hex_masks:
            first, last = line.split(" (")
            _, size, affine, balanced = first.split()
            slices = tuple(map(int, last.rstrip(")").split(", ")))
            expected[(int(affine), int(balanced), slices)] = int(size)
    assert len(expected) == 17
    forms = linear(13)
    for suffix in ("", "-alt"):
        print("Seed", "B" if suffix else "A")
        assert family(suffix, masks, forms) == expected
    # Bound each ordered orbit by the product of the two group orders.
    order = prod(2048 - (1 << i) for i in range(11))
    lower = order * sum(Fraction(1, h) for h in (252, 252, 42))**2 / 2
    exact = int((ROOT / "count.txt").read_text().split()[-1])
    assert 387 * 10**30 < lower <= exact
    assert str(lower) in (ROOT / "count.md").read_text()
    combined = exact + sum(k[0] == 0 for k in expected)
    for name in ("overview.md", "README.md"):
        assert str(combined) in (ROOT / name).read_text()
    print("Elementary lower bound on selector classes", lower)
    print("Combined class count", combined)


if __name__ == "__main__":
    main()
