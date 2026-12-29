"""Summarize the six-coordinate reduction without any external classification.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import combinations
from collections import Counter
from quadratic14 import rank


def classify(cubic):
    # Half the weight modulo two is the parity of complementary pairs.
    if sum(x^63 in cubic for x in cubic if x < 32) % 2:
        return "Weight two modulo four"
    # B[a][b] encodes the functional T(a,b,-) by its six coefficients.
    B = [[0]*64 for a in range(64)]
    for m in cubic:
        for i,j in combinations([1<<k for k in range(6) if m>>k & 1],2):
            B[i][j] ^= m ^ i ^ j
            B[j][i] ^= m ^ i ^ j
    for i in range(1,64):
        if i & (i-1):
            for j in [1,2,4,8,16,32]:
                B[i][j] = B[i & -i][j] ^ B[i & (i-1)][j]
        for j in range(1,64):
            if j & (j-1):
                B[i][j] = B[i][j & -j] ^ B[i][j & (j-1)]
    if any(not any(row) for row in B[1:]):
        return "Support below six"
    low = [i for i in range(1,64) if B[i].count(0) == 16]
    if rank(low)==3 and all(not B[i][j] for i in low for j in low):
        return "Three-dimensional subspace with vanishing pair contractions"
    raise ArithmeticError("Unclassified cubic part")


def main():
    counts = Counter()
    tail = [sum(c) for c in combinations([2,4,8,16,32],3)]
    for initial in ([7],[7,25]):
        for mask in range(1024):
            terms = initial + [m for j,m in enumerate(tail) if mask >> j & 1]
            counts[classify(set(terms))] += 1
    for key,n in sorted(counts.items()):
        print(key,n)
    if sorted(counts.values()) != [208,816,1024]:
        raise ArithmeticError(counts)


if __name__=='__main__':
    main()
