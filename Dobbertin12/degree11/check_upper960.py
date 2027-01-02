"""Finite comparisons in upper960.md. Run with assertions enabled."""
from itertools import product
from collections import Counter

# Degree five in ten variables gives even weight.
for d in range(50, 1025, 2):
    assert d*(1024-d) < 151*(d-32)**2

# Explicit Walsh check at d=48 for the Kasami-Tokura representative.
support = [x for x in range(1024) if x >> 7 == 0 and
           ((x & 3) == 3) != ((x & 12) == 12)]
spectrum = Counter(abs(sum((-1)**((x & u).bit_count())
                           for x in support)) for u in range(1024))
assert spectrum == {48: 8, 16: 120, 0: 896}
print("d=48 multiplicities by magnitude", dict(sorted(spectrum.items())))

minimum = 3*512*48
for c in (94, 96, 98):
    t = c-88
    all_large = 3*((512-150-3)*(t-4)**2 + 150*t*t + 3*(t+8)**2)
    no_large = 3*(509*(t-4)**2 + 3*(t+8)**2)
    assert no_large < minimum
    if c == 98:
        for a, b in product((2, 6, 10), repeat=2):
            if abs(a-b) == 8 or a+b == 8:
                assert min(a, b) == 2
        all_large -= 506*(6**2-2**2)
    assert all_large < minimum
    print("c", c, "bounds without and with nonexceptional large coefficient",
          no_large, all_large, "required", minimum)
    for a in range(c % 4, c-79, 4):
        if (c-80-a)**2 >= 96:
            assert a <= c-92
    if c < 98:
        assert 2*(c-92)**2 < 64
assert 3*36 < 32+2*48
assert {a*a+b*b for a, b in product((-6, -2, 2, 6), repeat=2)
        if a-b == 8} == {40}

# Check the final overlap calculation using truth tables and Möbius inversion.
def coefficient(table, monomial):
    return sum(y for x, y in enumerate(table) if x & ~monomial == 0) % 2


a, b, d, g, h = (1, 2, 4, 8, 16)
checked = 0
for sl, sm, lam in product(range(16), range(16), range(2)):
    lm, lf, mf = [], [], []
    for x in range(32):
        z = 8 + (x & 7)
        l = ((x & (a+b)) == a+b) ^ ((z & sl).bit_count() % 2)
        m = ((x & (a+d)) == a+d) ^ ((z & sm).bit_count() % 2)
        f = ((x & (g+h)) == g+h) * ((x & a) ^ lam)
        lm.append(l*m)
        lf.append(l*f)
        mf.append(m*f)
    left, right = coefficient(lf, a+b+g+h), coefficient(mf, a+d+g+h)
    lb, md = int(bool(sl & b)), int(bool(sm & d))
    assert coefficient(lm, a+b+d) == 1 ^ lb ^ md
    assert left == 1 ^ lb ^ lam and right == 1 ^ md ^ lam
    assert coefficient(lm, a+b+d) or left or right
    checked += 1
print("Final affine coefficient patterns checked", checked)

# Remaining types at 960.
assert 8*448-7*424 < 6*104 and 8*448-7*428 < 6*100
assert 4*(426-421) < 3*8
assert 4*(480-422) < 3*78 and 4*(480-428) < 3*70
assert 16*(12+16)-32 < 422
assert 8*416-7*422 < 6*64 and 16*(416-36)-14*422 == 172
for u in range(4, 33):
    assert 8*(2*(u-2)**2-2) >= 3*u*u
assert 3*512//8 == 192 > 172
print("Remaining type restrictions at weight 960 passed.")
