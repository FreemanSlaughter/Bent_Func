"""Verify rank and finite inequalities for q=W/8 mod 2 of polar rank 12."""
from fractions import Fraction
import secondary as exterior


def check():
    exterior.N = 12
    exterior.FULL = (1 << 12) - 1
    exterior.PAIRS = [3 << j for j in range(0, 12, 2)]
    K = exterior.degree_map(3, 4)[1]
    product = exterior.multiply(exterior.divided(1), 1 << 5)  # Q x1 x3
    r = exterior.pairing_rank(K, K, product)
    s = exterior.pairing_rank(K, K, exterior.divided(2))
    print('kernel dimension and pairing ranks', len(K), r, s)
    assert (len(K), r, s) == (430, 148, 364)

    alpha = Fraction(63, 128)
    e = Fraction(364, 4096)
    assert 23*alpha + 44*Fraction(728+148, 8192) > 16
    assert 2*(16-23*alpha)/44 < Fraction(62, 256)
    count = 0
    for t in range(-12, 13):
        for u in range(-12, 13):
            if (t-u) % 4:
                continue
            count += 1
            a, b = (t+u)//2, (t-u)//2
            q = t % 2
            i, j, k = (v % 4 == 2 for v in (t, a, b))
            d = 144-23*q-44*i-a*a-b*b
            assert d >= 0
            assert a*a+7*d >= 121*q+120*j-20*i+20*k
            if not k:
                assert a*a+4*d >= 121*q+100*j
    print('ordered residue pairs checked', count)
    upper = (64+7*16-282*alpha-408*e)/20
    lower = 121*alpha+100*e-4*(16-23*alpha-44*e)
    print('cubic weight at most', upper, 'mean square at least', lower)
    assert upper == Fraction(121, 2560) < Fraction(1, 8)
    assert lower == Fraction(16733, 256) > 64


if __name__ == '__main__':
    check()
