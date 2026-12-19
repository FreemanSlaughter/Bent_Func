"""Exhaustively verify the equality example for ten inputs.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Run with Python 3.10+ and assertions enabled.
"""
from collections import Counter


def multiply(a, b):
    """GF(32) polynomial-basis multiplication modulo X^5 + X^2 + 1."""
    v = 0
    while b:
        if b & 1:
            v ^= a
        a <<= 1
        if a & 32:
            a ^= 0b100101
        b >>= 1
    return v


def spectrum(mask, table):
    a = [1 - 2 * ((mask & y).bit_count() & 1) for y in table]
    d = 1
    while d < len(a):
        for start in range(0, len(a), 2*d):
            for i in range(start, start+d):
                a[i], a[i+d] = a[i]+a[i+d], a[i]-a[i+d]
        d *= 2
    return Counter(abs(v) for v in a)


def check():
    assert all(len({multiply(a, b) for b in range(32)}) == 32 for a in range(1, 32))
    table = [multiply(x, y) | (multiply(y, multiply(y, y)) << 5)
             for x in range(32) for y in range(32)]
    peaks = Counter()
    for mask in range(1, 1024):
        counts = spectrum(mask, table)
        expected = {32: 1024} if mask & 31 else {0: 1008, 256: 16}
        assert counts == expected, (mask, counts)
        peaks[max(counts)] += 1
    assert peaks == {32: 992, 256: 31}
    print('Nonzero masks by Walsh peak:', dict(peaks))
    print('Minimum component nonlinearity:', (1024-max(peaks))//2)


if __name__ == '__main__':
    check()
