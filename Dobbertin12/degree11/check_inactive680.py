"""Small six-bit checks for the inactive lower bound in inactive680.md."""
import numpy as np


def mask(row):
    return np.bitwise_or.reduce(row.astype(np.uint64) << np.arange(64, dtype=np.uint64))


def check_six_bits():
    x = np.arange(64)
    f, g = x & 7 == 0, x >> 3 == 0
    mon = [mask(x & m == m) for m in range(64) if m.bit_count() <= 2]
    polys = np.zeros(1, dtype=np.uint64)
    for m in mon:
        polys = np.r_[polys, polys ^ m]
    assert len(polys) == 1 << 22
    linear = (np.bitwise_count(x[:, None] & x) % 2).astype(np.int64)
    aff = np.r_[linear, linear ^ 1]
    for r in (1, 2, 3):
        core = f ^ g ^ linear[(1 << r)-1, x & (x >> 3)]
        candidates = core ^ aff
        counts = []
        for word in candidates:
            d = word.sum()
            if d >= 24:
                continue
            assert d in (18, 22)
            counts.append(int(d))
            hits = linear[1:] @ word
            assert min(hits.min(), d-hits.max()) >= 4
            hits = 32-hits
            assert min(hits.min(), 64-d-hits.max()) >= 4
            restricted_weights = np.bitwise_count(polys[1:] & mask(1 ^ word))
            assert restricted_weights.min() >= 4
            if d == 18:
                assert r == 1
                assert np.array_equal(word, (f ^ g) ^ ((x & 9) == 0))
        assert sorted(counts) == {1: [18,22,22], 2: [22,22,22], 3: [22]}[r]
        print('Rank', r, 'weights below 24', sorted(counts))


def example():
    x = np.arange(2048)
    f, g = x & 7 == 0, x & 56 == 0
    i, j = x & 1, x >> 3 & 1
    z, u = x >> 6 & 15, x >> 10
    q, h = (z & 3 == 3) ^ (z & 12 == 12), x & 9 == 0
    Z = z == 15
    K = f ^ (f & j) ^ (g & i)
    R = Z ^ (z == 3) ^ f ^ h
    T = f ^ g ^ (u & (q ^ h))
    B = (f & g) ^ (u & (((f ^ g) & (q ^ h)) ^ (q & h) ^ Z)) ^ K ^ (u & R)
    assert T.sum() == 680 and B[(T == 0) & (u == 0)].sum() == 0
    assert B[T == 0].sum() == 22
    print('Polynomial model at weight 680 attains 22 inactive errors.')


if __name__ == '__main__':
    assert __debug__
    check_six_bits()
    example()
