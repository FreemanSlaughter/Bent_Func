"""Independent verification via augmented multiplication matrices, no kernels.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import combinations
from fractions import Fraction

def mono(n, d):
    return [x for x in range(1 << n) if x.bit_count() == d]


def D(n, d):
    return [sum(3 << (2*i) for i in a) for a in combinations(range(n//2), d)]


def mul(x, terms):
    return sum(1 << (x + y) for y in terms if not (x & y))


def rank(cols):
    basis = {}
    for col in cols:
        while col:
            bit = col & -col
            if bit not in basis:
                basis[bit] = col
                break
            col ^= basis[bit]
    return len(basis)


for n, d in [(6,2), (8,2), (10,2), (10,3), (12,2), (12,3)]:
    ds = D(n, d)
    ranks = [rank([mul(x,ds) for x in mono(n,j)]) for j in range(n-2*d+1)]
    print(n, d, ranks, sum(ranks))


def correction(d, j, forms):
    s = forms[0].bit_count()
    assert all(f.bit_count() == s for f in forms)
    ds = D(10, d)
    core = mono(10, j)
    low = mono(10, j+s-2*d)
    U = [mul(x,ds) for x in core]
    V = [mul(x,ds) for x in low]
    augmented = [(mul(x,ds)<<1024) ^ mul(x,forms) for x in core] + V
    return rank(augmented)-rank(U)-rank(V)


for d in [2,3]:
    j = 6-d
    for x in [1,5]:
        forms = [x+y for y in D(10,d-2) if not x&y]
        print('d',d,'coefficient',forms,'ranks', [correction(d,i,forms) for i in range(j,j+1+(x==1))])
print('Q',correction(2,4,D(10,1)))
print('budget',Fraction(81*4096 - 92*1984, 88))
print('rank12 deficit',Fraction(92*2016+176*364+88*1092,4096))
for q in (0,1):
    for p in (0,1):
        H=q^p
        eta=2*p-1
        tstar=eta*(23-2*H)
        vals = [t for t in range(-24,25) if t%8 == 1 + 2*q + 4*p]
        assert max(map(abs,vals)) == abs(tstar)
        assert all(2*(21-eta*t) <= tstar*tstar-t*t for t in vals)
print('odd residue cases verified')
