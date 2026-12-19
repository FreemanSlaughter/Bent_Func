"""Check numerical inequalities in mixed.md using exact rational arithmetic."""
from fractions import Fraction as F

for r in (0, 2, 4, 6, 8):
    for b in (-1, 0, 1):
        beta = F(b,2**(r//2))
        a = (1-beta)/2
        B = 2**(r//2)-11+46*beta
        if B < 0:
            continue
        if r == 0:
            assert beta == 1
            continue
        if r == 2:
            assert beta == F(1,2) and 4*B/176 < F(3,8)
            d = 4
        else:
            d = r + (not b)
            assert B/88 < (1+beta-F(1,2)-F(2,2**(r//2)))/4
        assert 22*a-B/4>0 and (22*a-B/4)**2>2**d*a/4
        print(r, beta, d, B)
