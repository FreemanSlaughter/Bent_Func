"""Exact comparisons for npos1024.md. Run with assertions enabled."""
from fractions import Fraction
from functools import cache
from itertools import product


def m(i):
    return 128 - (128 >> i)


def weights(i):
    return (120, 136) if i == 4 else (m(i), 128, 256-m(i))


def triangle(a, b, c):
    return 2*max(a, b, c) <= a+b+c


@cache
def shift(u):
    """Minimum charge at internal frequency 00 over G10."""
    def value(x):
        return x//2 + max(0, x//2 - 8)

    # Magnitudes are even with common residue modulo four.
    # Extend a one-point mass by a second value of mass zero.
    best = max(value(x) + (value(y) - value(x))*Fraction(u-x*x, y*y-x*x)
               for x in range(0, 17, 2) for y in range(x+4, 261, 4)
               if x*x <= u <= y*y)
    return max(0, 18*u - 256*best)



def check_differences():
    """Check the mixed and edge differences, including the carry on u+v=A."""
    for k, b, A, f, g, a, d, R, E in product((0, 1), repeat=9):
        def word(u, v, z):
            return (2*(z ^ k) + 4*(A + z*u + b*v)
                    + 8*((f+z*g)*u + (a+z*d)*v + (R+z*E)*u*v))

        def active(u, v):
            z = 1-k
            sign = (-1)**(A + z*u + b*v)
            return ((word(u, v, z) - 2*sign)//8) % 2

        p, q, r, t = (active(u, v) for u, v in product((0, 1), repeat=2))
        assert (p ^ q ^ r ^ t) == (R ^ ((1-k) & (b ^ E)))
        assert (p ^ r) == (f ^ ((1-k) & (1 ^ g ^ A)))
        assert (p ^ q) == (a ^ ((1-k) & d) ^ (b & (1 ^ A)))

        def off(u, v):
            X = word(u, v, k)
            assert X % 8 == 0
            return (X//8) % 2

        if not k and not b and not A:
            assert (off(0, 0), off(0, 1), off(1, 0), off(1, 1)) == (0, a, f, a ^ f ^ R)
        if not k and b:
            assert off(0, A) ^ off(1, A) == f ^ (A & R)
        if k and not b:
            assert off(A, 0) ^ off(A, 1) == a ^ d ^ (A & (R ^ E))
        if k and b:
            assert off(0, A) ^ off(1, 1-A) == f ^ g ^ a ^ d ^ ((1-A) & (1 ^ R ^ E))


def profiles():
    for i, l in product(range(1, 5), range(5)):
        if not triangle(i, l, 4):
            continue
        for k, b, c, h in product(weights(4), weights(i), weights(l), weights(i)):
            if i+l == 4 and 128 not in (b, c) and (128-b)*(128-c) != 128*(128-k):
                continue
            s = 256 - (k+b+c)//2
            u, v, w = (256-s-x for x in (b, k, c))
            if min(s, u, v, w) < 0:
                continue
            extra = [0, 24 if h == 64 else 0, 6, 4 if l == 1 else 6,
                     10 if l == 0 else 6][i]
            j = max([0, 56, 58, 60, 66][i], h//2 + extra)
            e0 = 10 if c == 0 else 0
            if 64 in (b, c):
                e0 = 3 if i+l == 4 else 4
            base = 56*j + 14*(256-s) + shift(u)
            if base + 28*e0 > 6256:
                continue
            for a, d, r, q in product(range(5), repeat=4):
                if not (triangle(a, d, 4) and triangle(r, q, 4) and
                        triangle(a, r, i) and triangle(d, q, i) and
                        triangle(a, q, l) and triangle(d, r, l)):
                    continue
                p = max(0, (m(a)+m(d)+m(r)+m(q)-256)//2)
                y = max(0, (m(a)+m(r)-h)//2)
                left = 6256 - base - 12*(p + max(y, 2*y-2*j+h)) - 28*e0
                if left < 0:
                    continue
                # One of R, R+N has zero polar.
                assert a*r == 0 and y == 0
                # Both Y slices equal zero (a=0) or L (r=0), and g'=0.
                assert left < 12*(64 + m(i)//2 - j)
                assert left < 12*(64 - j + h//2)
                # The affine branch of the paired coefficient vanishes.
                lower = 56 + (m(i)+m(l)-(256-k if a else k))//2
                assert left < 12*(max(lower, p)-p)
                # The constant z coefficient is zero.
                assert 6256-base < 12*(s+(u if a else 0)) + 16*e0
                margin = 6256-base - 14*(w if a else v)
                if margin < 28*e0:
                    continue
                # f=0 on all x if R=0, and on N=0 if R=N.
                if a:
                    assert b == 64
                    assert margin < 28*e0 + 24*max(0, 8-e0)
                else:
                    assert margin < 28*e0 + 12*(max(0, 32-e0)+max(0, 32-e0-v))
                # g=1. A nonzero affine defect costs twice on G00 except for e.
                affine = (4*s - 16 - (256 >> i) - (256 >> l))//8
                assert margin < 28*e0 + 24*max(0, affine-e0)
                for e in range(e0, s+1):
                    if 52*e > margin:
                        break
                    if c == 0 and e % 2:
                        continue
                    if i+l == 4 and 64 in (b, c) and e % 2 == 0:
                        continue
                    yield (10*i+l, k, b, c, s, u, v, w, h, j, 'N' if a else '0',
                           e, margin-52*e)


def walsh(v):
    if len(v) == 1:
        return v
    a = walsh(v[::2])
    b = walsh(v[1::2])
    return [x+y for x, y in zip(a, b)] + [x-y for x, y in zip(a, b)]


def rectangle():
    zero = [x for x in range(16) if (x & (x >> 1) & 5).bit_count() % 2 == 0]
    for t in range(32):
        support = [y for y in zero if ((y & t).bit_count() + (t >> 4)) % 2]
        if len(support) == 4:
            for x in zero:
                v = [0]*256
                for y, z in product(zero, repeat=2):
                    v[y+16*z] = -1 if y == x and z in support else 1
                yield sum(map(abs, walsh(v)))


if __name__ == '__main__':
    check_differences()
    print('il k b c s u v w h j0 R e remaining')
    for row in profiles():
        print(*row)
    values = list(rectangle())
    assert len(values) == 150 and set(values) == {1520}
    print('Type 22, e=4, signed absolute sum 1520 in all 150 cases up to transpose.')
