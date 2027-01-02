"""The Gram floors used in r10pairs.md and r10lp.md are attained.

Let n be 6, 8, or 10, and let E be the space of words of F_2^(n+2) modulo the all-ones word.  The even
classes form an n-space V with the symplectic form induced by the dot product, and the odd classes
form an affine space over V.  In the coordinates v_1,...,v_n of the representative whose last entry
vanishes, that form is e_2, the sum of all x_i x_j, of rank n.  Its divided powers are the elementary
symmetric forms e_4 and e_6, since the number of perfect matchings of 2k points is odd.

The program checks that the following supports have indicators of the stated degree and top part.

  n=6,  classes of weight 1:       8 points, degree 4, top e_4 = Gamma_2.
  n=8,  classes of weight 0 or 2: 46 points, degree 4, top e_4 = Gamma_2.
  n=8,  classes of weight 1:      10 points, degree 6, top e_6 = Gamma_3.
  n=10, classes of weight 2:      66 points, degree 6, top e_6 = Gamma_3.
  n=10, classes of weight 1 or 3: 232 points, degree 4, top e_4 = Gamma_2.
  n=10, classes of weight 1:      12 points, degree 8, top e_8 = Gamma_4.

For n=10 it also checks that the Gram routine of check_r10pairs.py returns exactly these sizes.
Run python3 r10lp_sharp.py.  Standard library only.
"""
from itertools import combinations

import check_r10pairs as old


def anf(tt, n):
    a = list(tt)
    for i in range(n):
        for x in range(1 << n):
            if x >> i & 1:
                a[x] ^= a[x ^ (1 << i)]
    return a


def support(n, weights):
    m = n + 2
    pts = set()
    for w in weights:
        for c in combinations(range(m), w):
            v = [0] * m
            for k in c:
                v[k] = 1
            if v[m - 1]:
                v = [1 - b for b in v]
            pts.add(sum(v[k + 1] << k for k in range(n)))
    return pts


def test(n, weights, size, degree):
    pts = support(n, weights)
    assert len(pts) == size
    a = anf([int(x in pts) for x in range(1 << n)], n)
    top = max(bin(x).count('1') for x in range(1 << n) if a[x])
    assert top == degree
    # the top part is the sum of all monomials of that degree
    assert all(a[x] == 1 for x in range(1 << n) if bin(x).count('1') == degree)
    print(f'n={n:2d}  weights {weights}:  {size:3d} points, degree {degree}, top part e_{degree}')
    return pts


if __name__ == '__main__':
    test(6, (1,), 8, 4)
    test(8, (0, 2), 46, 4)
    test(8, (1,), 10, 6)
    test(10, (2,), 66, 6)
    test(10, (1, 3), 232, 4)
    test(10, (1,), 12, 8)
    e = {d: tuple(sorted(sum(1 << k for k in c) for c in combinations(range(10), d))) for d in (2, 4, 6, 8)}
    assert old.hr(e[2]) == 5
    assert set(old.sq(e[2])) == set(e[4])
    assert set(old.mul(old.sq(e[2]), e[2])) == set(e[6])
    assert (old.gram(e[4]), old.gram(e[6]), old.gram(e[8])) == (232, 66, 12)
    print('Gram floors for the tops e_4, e_6, e_8 on ten bits:', old.gram(e[4]), old.gram(e[6]), old.gram(e[8]))
    # negative control: a neighboring support does not have low degree
    pts = support(10, (2,))
    pts.add(0)
    a = anf([int(x in pts) for x in range(1024)], 10)
    assert max(bin(x).count('1') for x in range(1024) if a[x]) == 10
    print('control: adding the zero class to the 66 points raises the degree to 10')
    print('the floors 8, 46, 66, 232 (and 10, 12) are attained')
