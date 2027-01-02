"""Second computation of the section floors S1 of top11_c51.md, by exact minima on six bits.

Let s=w0w1+w2w3+w4w5 on six bits, with levels L0 (36 points) and L1 (28 points), and G=Gamma_2(s).  A section on
a fibre level restricts, slice by slice, to words G+c with c cubic or lower, and the slices of one fibre differ by
quadratic or lower words (top11_c51.md).  So each slice on a level L_b has weight at least mu_b, the least weight
on L_b in the class of G+c modulo RM(2,6).  This program computes mu_b for every class, by syndromes modulo
RM(2,6) restricted to L_b and a search over the words of L_b by increasing weight, and the joint values (mu_0, mu_1)
over all classes of G+RM(3,6).  It asserts that every mu_b is odd and at least one, and that mu_0+mu_1>=4.  These
give the floors 4 mu_b>=4 on a level of the special fibre and 2 mu_0+2 mu_1>=8 on a level of a balanced fibre.

The proof in the note uses only parity and the minimum distance of RM(4,6), checked in check_top11_c51.py.  This
computation is independent of it and also shows that the minima 1 and 4 are attained by classes.

Run python3 top11_c51_six.py.  Standard library only.  About ten seconds.
"""
import sys
import time
from collections import Counter
from itertools import combinations

t0 = time.time()
N = 64


def bit(v, i):
    return v >> i & 1


S = [bit(w, 0) & bit(w, 1) ^ bit(w, 2) & bit(w, 3) ^ bit(w, 4) & bit(w, 5) for w in range(N)]
P3 = [[bit(w, 0) & bit(w, 1), bit(w, 2) & bit(w, 3), bit(w, 4) & bit(w, 5)] for w in range(N)]
G = [(a & b) ^ (a & c) ^ (b & c) for a, b, c in P3]
LEV = {b: [w for w in range(N) if S[w] == b] for b in (0, 1)}
assert (len(LEV[0]), len(LEV[1])) == (36, 28)


def mono(T):
    return [int(all(bit(w, i) for i in T)) for w in range(N)]


def rm(r, lo=0):
    return [mono(T) for d in range(lo, r + 1) for T in combinations(range(6), d)]


def pack(word, b):
    return sum(word[w] << k for k, w in enumerate(LEV[b]))


def rref(rows):
    """Reduced echelon basis {leading bit: row} of the span of rows (integers as bit vectors)."""
    basis = {}
    for x in rows:
        for h in sorted(basis, reverse=True):
            if x >> h & 1:
                x ^= basis[h]
        if x:
            h = x.bit_length() - 1
            for k in basis:
                if basis[k] >> h & 1:
                    basis[k] ^= x
            basis[h] = x
    return basis


def syndrome(basis, x):
    for h in sorted(basis, reverse=True):
        if x >> h & 1:
            x ^= basis[h]
    return x


B2 = {b: rref([pack(v, b) for v in rm(2)]) for b in (0, 1)}
B3 = {b: rref([pack(v, b) for v in rm(3)]) for b in (0, 1)}
for b in (0, 1):
    n = len(LEV[b])
    assert len(B2[b]) == 21, ('dimension of RM(2,6) on a level', b, len(B2[b]))
    assert len(B3[b]) == n - 1, ('RM(3,6) on a level is not the even-weight code', b, len(B3[b]))
    assert all(bin(v).count('1') % 2 == 0 for v in B3[b].values())
print('RM(2,6) on L0 and L1: dimension 21; RM(3,6) on each level: the even-weight code (dimensions 35, 27)')

# least weight in each class modulo RM(2,6) on each level, by increasing weight
MU = {}
for b in (0, 1):
    n = len(LEV[b])
    need = 2 ** (n - 21)
    table = {}
    for k in range(n + 1):
        for T in combinations(range(n), k):
            sy = syndrome(B2[b], sum(1 << i for i in T))
            if sy not in table:
                table[sy] = k
        if len(table) == need:
            break
    assert len(table) == need
    MU[b] = table
    print(f'level L{b}: {need} classes modulo RM(2,6), least weights {sorted(Counter(table.values()).items())}')

# joint classes of G + RM(3,6): the cubic monomials span the joint image modulo RM(2,6) on both levels
SHIFT = 64


def joint(word):
    return syndrome(B2[0], pack(word, 0)) | syndrome(B2[1], pack(word, 1)) << SHIFT


gens = rref([joint(v) for v in rm(3, 3)])
classes = [0]
for v in gens.values():
    classes += [c ^ v for c in classes]
assert len(classes) == len(set(classes)) == 2 ** len(gens)
g = joint(G)
pairs = Counter()
for c in classes:
    x = c ^ g
    s0 = syndrome(B2[0], x & ((1 << SHIFT) - 1))
    s1 = syndrome(B2[1], x >> SHIFT)
    pairs[MU[0][s0], MU[1][s1]] += 1
print(f'joint image of the cubic words: dimension {len(gens)}, {len(classes)} classes of G+RM(3,6)')
for k in sorted(pairs):
    print(f'  (mu_0, mu_1) = {k}: {pairs[k]} classes')
assert all(a % 2 == 1 and b % 2 == 1 for a, b in pairs), 'a class with an even least weight'
assert min(a for a, _ in pairs) == 1 and min(b for _, b in pairs) == 1
assert min(a + b for a, b in pairs) == 4
print('S1: a level of the special fibre has weight >= 4 min mu_b = 4, a level of a balanced fibre >= '
      '2 min(mu_0+mu_1) = 8')
print(f'time {time.time() - t0:.0f} s')
