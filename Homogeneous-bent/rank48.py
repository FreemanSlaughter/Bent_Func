"""Independent rank calculation for the (48,24) example, without v24.txt.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

See README.md for the argument lifting the three small ranks to the full
linear systems. Only integer operations over GF(2) are needed.
"""
from itertools import combinations

K = 24
V = 8837338
STEP = 3                    # Group generator rotates by three positions.
ORDER = K // STEP

def rank(rows):
    pivots = {}
    for row in rows:
        while row and row.bit_length() in pivots:
            row ^= pivots[row.bit_length()]
        if row:
            pivots[row.bit_length()] = row
    return len(pivots)

def rotate(mask, j):
    j %= K
    return ((mask << j) | (mask >> (K-j))) & ((1 << K)-1)

def subsets(size, support=(1<<K)-1):
    bits = [1<<i for i in range(K) if (support >> i) & 1]
    return [sum(t) for t in combinations(bits, size)]

def main():
    triples = subsets(3)
    index = {t:i for i,t in enumerate(triples)}
    pairs = [subsets(2,rotate(V,i)) for i in range(K)]

    def relations():
        # Row labels of the pair system are (column index, triple).
        # Contract the cubic output of column a along column b. For a != b
        # add the reversed order. For a == b use the single square.
        for p in range(STEP):
            u = 1<<p
            for i in range(K):
                for j in range(i,K):
                    row = 0
                    for a,b in {(i,j),(j,i)}:
                        for pair in pairs[b]:
                            if not u & pair:
                                # Rotate the row label to its orbit representative.
                                t = rotate(pair|u, -(a//STEP)*STEP)
                                row ^= 1 << ((a%STEP)*len(triples)+index[t])
                    yield row

    # Each coefficient column now labels an orbit of five-element subsets.
    labels = {}
    n = 0
    for m in subsets(5):
        if m not in labels:
            for j in range(0,K,STEP):
                labels[rotate(m,j)] = 1<<n
            n += 1

    def rows(size):
        for i in range(STEP):
            removed = subsets(size,rotate(V,i))
            for t in subsets(5-size):
                row = 0
                for a in removed:
                    if not t & a:
                        row ^= labels[t|a]
                yield row

    base = list(rows(2))
    extra = list(rows(4))
    ranks = rank(relations()), rank(base), rank(base+extra)
    if (n,len(base),len(extra)) != (5313,6072,72) or ranks != (900,5172,5244):
        raise ArithmeticError("Unexpected dimensions or ranks")
    print("Orbit ranks of relations, pairs and combined system:", *ranks)
    print("Full ranks of pairs and combined system:", ORDER*ranks[1], ORDER*ranks[2])
    print("Independent gradient entries:", ORDER*(ranks[2]-ranks[1]))

if __name__ == "__main__":
    main()
