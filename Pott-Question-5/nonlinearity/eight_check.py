"""Verify the equality example for the covered eight-input families.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Run with Python 3.10+ and assertions enabled.
"""
from collections import Counter

from ten_check import spectrum


def multiply(a, b):
    """GF(16) polynomial-basis multiplication modulo X^4 + X + 1."""
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        if a & 16:
            a ^= 0b10011
        b >>= 1
    return result


def check():
    assert all(len({multiply(a, b) for b in range(16)}) == 16 for a in range(1, 16))
    table = [multiply(x, y) | (multiply(y, multiply(y, y)) << 4)
             for x in range(16) for y in range(16)]
    peaks = Counter()
    for mask in range(1, 256):
        counts = spectrum(mask, table)
        if mask & 15:
            assert counts == {16: 256}
        else:
            assert counts in ({0: 240, 64: 16}, {0: 252, 128: 4})
        peaks[max(counts)] += 1
    assert peaks == {16: 240, 64: 10, 128: 5}
    print('Nonzero masks by Walsh peak:', dict(sorted(peaks.items())))
    print('Minimum component nonlinearity:', (256-max(peaks))//2)


if __name__ == '__main__':
    check()
