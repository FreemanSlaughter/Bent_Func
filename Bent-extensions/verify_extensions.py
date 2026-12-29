"""Check nonextendability by graph monomials and slope equations.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu.
Python 3.10+ standard library.
"""
from itertools import combinations, product

M4 = ((1, 2, 4, 8), (6, 3, 12, 11), (5, 15, 7, 9))
M5 = ((1, 2, 4, 8, 16), (14, 1, 30, 20, 8),
      (3, 13, 1, 29, 6), (8, 23, 18, 6, 27))

def require(ok):
    if not ok:
        raise ArithmeticError('verification failed')

def inner(x, y):
    return (x & y).bit_count() % 2

def vector_xor(xs):
    v = 0
    for x in xs:
        v ^= x
    return v

def apply(cols, y):
    return vector_xor(c for j, c in enumerate(cols) if y & (1<<j))

def power(y, k, exponent, modulus):
    # Polynomial product using binary expansion of the exponent.
    terms = [[i<<j for i in range(k) if y & (1<<i)]
             for j in range(exponent.bit_length()) if exponent & (1<<j)]
    v = vector_xor(1 << sum(t) for t in product(*terms))
    while v >= 1<<k:
        v ^= modulus << (v.bit_length()-1-k)
    return v

def binary_rank(vectors):
    # Reduce a list of packed binary vectors by clearing lowest pivots.
    a = list(vectors)
    start = 0
    while start < len(a):
        if not a[start]:
            a[start] = a[-1]
            a.pop()
            continue
        pivot = a[start] & -a[start]
        for j in range(start+1, len(a)):
            if a[j] & pivot:
                a[j] ^= a[start]
        start += 1
    return start

def walsh(v):
    s = 1
    while s < len(v):
        for j in range(len(v)):
            if j & s:
                v[j-s], v[j] = v[j-s]+v[j], v[j-s]-v[j]
        s *= 2
    return v

def check(M, P, h, expected):
    k = len(M[0])
    q = 1<<k
    m = k-1
    V = range(q)
    require(len(M) == m and set(P) == set(V))
    print(f'Checking ({2*k},{m}) with permutation {P}')
    values = [sum(inner(x,apply(row,P[y]))<<j for j,row in enumerate(M)) ^ h[y]
              for y in V for x in V]
    for b in range(1,1<<m):
        W = walsh([1-2*inner(b, f) for f in values])
        require(set(map(abs, W)) == {q})
        require(len({vector_xor(apply(row,y) for j,row in enumerate(M) if b & (1<<j))
                     for y in V}) == q)
    anf = values.copy()
    for j in range(2*k):
        for i in range(q*q):
            if i & (1<<j):
                anf[i] ^= anf[i^(1<<j)]
    degree = max(i.bit_count() for i,a in enumerate(anf) if a)
    print('All components bent, maximum degree', degree)
    # Build the matrix by points. Its columns index the allowed monomials.
    masks = [sum(1 << j for j in J) for d in range(m+1)
             for J in combinations(range(2*k+m),d) if J != tuple(range(2*k,2*k+m))]
    rows = []
    for i,f in enumerate(values):
        t = i + q*q*f
        rows.append(sum(1<<j for j,u in enumerate(masks) if t&u == u))
    # Append the row-affinity tests as new columns. Column (y,x)
    # gives g(x,y)+g(0,y)+sum_{i in supp(x)}(g(e_i,y)+g(0,y)) = 0.
    extra = [0]*(q*q)
    for j in range(q*q):
        base, x = j & ~(q-1), j & (q-1)
        extra[j] ^= 1<<j
        extra[base] ^= 1<<j
        for i in range(k):
            if x & (1<<i):
                extra[base+(1<<i)] ^= 1<<j
                extra[base] ^= 1<<j
    r = binary_rank(rows)
    r2 = binary_rank([v ^ (e<<len(masks)) for v,e in zip(rows,extra)])
    print('Monomial columns, rank, rank with all row tests:', len(masks), r, r2)
    require(r==r2)
    edges = list(combinations(V,2))
    columns = [0]*(q*k)
    for j,(u,v) in enumerate(edges):
        slopes = [apply(c,u^v) for c in M]
        a, = [a for a in range(1,q) if not any(inner(a,c) for c in slopes)]
        for i in range(k):
            if a & (1<<i):
                columns[k*u+i] |= 1<<j
                columns[k*v+i] |= 1<<j
    s = binary_rank(columns)
    t = binary_rank(columns+[(1<<len(edges))-1])
    print('Edges, coefficient rank, augmented rank:', len(edges), s, t)
    require(s<t and (degree,len(masks),r,s,t)==expected)
    print('No Boolean extension exists.')

if __name__ == '__main__':
    check(M4,[0,1,2,10,4,5,15,7,8,11,12,6,14,13,3,9],
          [int(y%4==3) for y in range(16)],(3,231,207,57,58))
    check(M4,[power(y,4,7,19) for y in range(16)],
          [int(y%4==3) for y in range(16)],(4,231,207,57,58))
    check(M5,[power(y,5,3,37) for y in range(32)],
          [int(y%4==3) for y in range(32)],(3,1470,932,151,152))
