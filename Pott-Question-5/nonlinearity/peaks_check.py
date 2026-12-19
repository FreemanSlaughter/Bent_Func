"""Scalar sharpness checks for peaks.md.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Python 3.10+. Run with assertions enabled.
"""


def transform(a):
    """Unnormalized binary Walsh transform."""
    a = a[:]
    d = 1
    while d < len(a):
        for i in range(len(a)):
            if not i & d:
                a[i], a[i+d] = a[i]+a[i+d], a[i]-a[i+d]
        d *= 2
    return a


def examples(k):
    x0, x1, x2, y0, y1, y2, r, z = [(k >> i) & 1 for i in range(8)]
    a = int((x0 | x1 | x2) == 0)
    b = int((y0 | y1 | y2) == 0)
    return (
        (y0*y1 ^ y2) if r else a,
        int(k % 16 in (0, 1, 3)) ^ (r*((x0*x1) ^ (x2*y0))),
        (x0*y1 ^ x1) if r else a,
        (x0*x1 ^ x2) if r else a,
        (b ^ z) if r else a,
    )


def profile(f):
    signs = [1-2*a for a in f]
    w = transform(signs)
    assert all(v % 32 == 0 and abs(v) < 128 for v in w)
    s = sum(v % 64 != 0 for v in w)
    t = sum(abs(v) == 96 for v in w)
    e = sum(abs(v) == 64 for v in w)
    moment = sum(v**4 for v in w)
    assert moment % 256**3 == 0
    ac = [sum(signs[x]*signs[x ^ a] for x in range(256)) for a in range(256)]
    assert all(v % 64 == 0 for v in ac)
    # Directions of constant derivative form a subspace. Its codimension
    # equals the minimum number of input coordinates up to an affine term.
    size = sum(abs(v) == 256 for v in ac)
    assert size and not size & (size-1)
    return s, t, e, moment // 256**3, 8 - (size.bit_length()-1)


if __name__ == '__main__':
    expected = [(16, 2, 8, 19, 7), (16, 3, 6, 22, 5), (16, 4, 4, 25, 5),
                (16, 6, 0, 31, 4), (32, 4, 0, 22, 8)]
    actual = [profile(f) for f in zip(*(examples(k) for k in range(256)))]
    assert actual == expected
    print('s  t e  J d')
    for s, t, e, moment, d in actual:
        print(s, t, e, moment, d)
