"""Finite certificates for the coupled family in Polujan-Pott Problem 5.1.

Run python3 verify51.py with assertions enabled. No external packages required.
Each integer encodes a binary vector with coordinate 0 in the low bit.
Call anf(20) to get the monomials of the 20-variable example.
"""
from itertools import combinations, permutations, product
from functools import reduce
from operator import xor

# h_4^{10}, Appendix A of arXiv:1908.11271v5.
hstr="""015 016 017 019 023 024 026 028 029 034 035 037 038 039 046
056 057 059 068 069 089 124 127 128 129 135 136 137 145 148
156 158 159 167 169 178 179 189 236 238 245 246 247 249 257
258 269 278 279 289 346 348 349 357 359 367 368 369 379 389
457 458 459 468 469 478 479 489 567 579 589 679"""
H = [tuple(map(int, word)) for word in hstr.split()]

# n : (masks of the four alternating matrices, ordered basis)
SEEDS = {
    12: ([1361, 5419, 27009, 2180],
         [2116, 3911, 1217, 2113, 3308, 376, 1375, 3047, 3265, 640, 2440, 3599]),
    14: ([52097040, 208469409, 112892791, 38892659],
         [9539, 12726, 9606, 10236, 14087, 212, 7457, 9254, 2285, 5893, 6293, 5949, 8187, 5383]),
    16: ([5676121607430, 8669903714677, 18083271090632, 12758048485853],
         [16914, 31991, 18757, 57487, 35772, 52712, 29466, 26368, 9567, 61088, 56143, 13661, 28455, 40959, 50737, 45121]),
    18: ([58888016376959537194, 23938230463395744358, 22275013146522376449, 19713287080976216187],
         [152809, 197687, 51604, 13349, 224498, 236075, 95156, 101333, 139971, 145507, 242715, 179542, 142124, 26880, 201972, 115750, 79561, 96296]),
}

BLOCK_BASIS = [554,5,334,68,756,656,241,250,790,258]
BLOCK_PHI = 798
MOD = {3:11, 5:37}
def dot(a,b):
    return (a & b).bit_count() & 1


def indices(x):
    return (i for i in range(x.bit_length()) if x >> i & 1)


def comb(vectors,mask):
    return reduce(xor,(vectors[i] for i in indices(mask)),0)


def null(rows,n):
    """Nullspace basis by binary row reduction, pivot on highest 1."""
    piv = {}
    for x in rows:
        while x:
            i = x.bit_length()-1
            if i not in piv:
                piv[i] = x
                break
            x ^= piv[i]
    basis = []
    for i in range(n):
        if i not in piv:
            x = 1 << i
            for j in sorted(piv):
                x |= dot(x,piv[j]) << j
            basis.append(x)
    return basis


def cube(m,v):
    """Cube modulo the binary polynomial MOD[m], m=3 or m=5."""
    def multiply(x,y):
        s = 0
        while y:
            if y & 1:
                s ^= x
            x <<= 1
            y >>= 1
            if x >> m:
                x ^= MOD[m]
        return s
    return multiply(multiply(v,v),v)


def cubic_terms(n,f,basis):
    """Return monomials of f in a new basis after correcting its linear part."""
    assert len(basis)==n and all(0 < x < 1<<n for x in basis)
    assert not null(basis,n)
    assert f(0)==0 and all(f(x^y) == f(x)^f(y) for x,y in combinations(basis,2))
    return [(i,j,k) for i,j,k in combinations(range(n),3)
            if f(basis[i]^basis[j]^basis[k]) ^ f(basis[i]) ^ f(basis[j]) ^ f(basis[k])]


def quadratic(d,mask,x):
    return sum((x>>i) & (x>>j) & (mask>>k) & 1
               for k,(i,j) in enumerate(combinations(range(d),2))) & 1


def block():
    def g(w):
        u,v = w>>5, w & 31
        return dot(u,cube(5,v)) ^ quadratic(5,BLOCK_PHI,v)

    def q(w):
        return w & (w>>1) & 1

    b = BLOCK_BASIS
    G = cubic_terms(10,g,b)
    assert all(q(x)==0 for x in b)
    Q = [(i,j) for i,j in combinations(range(10),2) if q(b[i]^b[j])]
    return G,Q


def seed(n):
    if n==10:
        return H.copy()
    d = n-6
    masks,basis = SEEDS[n]
    def f(w):
        x,u,v = w & ((1<<d)-1), (w>>d)&7, w>>(d+3)
        return dot(u,cube(3,v)) ^ quadratic(d,masks[0]^comb(masks[1:],v),x)
    return cubic_terms(n,f,basis)


def anf(n):
    """Zero-based monomial triples of our n-variable example."""
    if n < 10 or n%2:
        raise ValueError("n must be even and at least 10")
    b = 10+n%10
    triples = seed(b)
    G,Q = block()
    for offset in range(b,n,10):
        triples += [(offset+i,offset+j,offset+k) for i,j,k in G]
        triples += [(0,offset+i,offset+j) for i,j in Q]
    return sorted(triples)


def verify_tensor(n,triples,pairs=None):
    # T[i][j] is the covector T(e_i,e_j,-). B[i] is B(e_i,-).
    T = [[0]*n for _ in range(n)]
    for term in triples:
        for i,j,k in permutations(term):
            T[i][j] ^= 1<<k
    assert not null((row for col in T for row in col),n)  # zero radical

    # Z packed in columns. The equations compare slots one and two.
    cen = null(((T[j][k] << (n*i)) ^ (T[i][k] << (n*j))
                for i,j,k in product(range(n),repeat=3)), n*n)
    count = 0
    B = [0]*n
    for i,j in (pairs or []):
        B[i] ^= 1<<j
        B[j] ^= 1<<i

    # For each nonzero idempotent D, check inconsistency of the equations
    # T(e_i,e_j,w) = B(D e_i,e_j).
    for code in range(1<<len(cen)):
        Z = comb(cen,code)
        D = [(Z>>(n*i)) & ((1<<n)-1) for i in range(n)]
        if any(comb(D,x) != x for x in D):
            continue
        count += 1
        if code == 0 or pairs is None:
            continue
        # The last bit 1 selects precisely the solutions of the inhomogeneous
        # equations. A basis tests that coordinate on all vectors.
        eq = [T[i][j] | (dot(D[i],B[j])<<n) for i,j in product(range(n),repeat=2)]
        assert all(x < (1<<n) for x in null(eq,n+1))
    assert count==2  # Zero and the identity are the only idempotents.
    return len(cen),count


def verify_h4():
    masks = [sum(1<<i for i in term) for term in H]
    f = [sum(x & a == a for a in masks) & 1 for x in range(1024)]
    # Direct Walsh sums, all 1024 coefficients.
    assert {abs(sum((-1)**(y^dot(u,x)) for x,y in enumerate(f)))
            for u in range(1024)} == {32}
    # Second derivatives are affine. Evaluate at 0,e_0,...,e_9.
    tests = [0] + [1<<i for i in range(10)]
    G = {}
    for a in range(1,1024):
        p = [b ^ f[x^a] for x,b in enumerate(f)]
        G[a] = {b for b in range(1024) if all(p[t]==p[t^b] for t in tests)}
    assert any(len(row)>2 for row in G.values())
    for a in G:
        for b in G[a]:
            if b>a:
                assert G[a] & G[b] == {0,a,b,a^b}


def matrix(d,q):
    A=[0]*d
    for k,(i,j) in enumerate(combinations(range(d),2)):
        if q>>k &1:
            A[i]^=1<<j
            A[j]^=1<<i
    return A

def inverse(A):
    d=len(A)
    R=[x | (1<<(d+i)) for i,x in enumerate(A)]
    for k in range(d):
        p=next(i for i in range(k,d) if (R[i]>>k)&1)
        R[k],R[p]=R[p],R[k]
        for i in range(d):
            if i!=k and R[i]>>k &1:R[i]^=R[k]
    return [i>>d for i in R]

def algdim(mats):
    d=len(mats[0])
    inv=inverse(mats[0])
    assert [comb(mats[0],x) for x in inv]==[1<<i for i in range(d)]
    mats=[[comb(A,x) for x in inv] for A in mats[1:]]
    queue=[[1<<i for i in range(d)]]
    piv={}
    for A in queue:
       x=sum(v<<(d*i) for i,v in enumerate(A))
       while x:
          i=x.bit_length()-1
          if i not in piv:
             piv[i]=x
             queue.extend([[comb(B,v) for v in A] for B in mats])
             break
          x^=piv[i]
    return len(piv)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError("Please enable assertions.")
    for m in (3,5):
        p=[cube(m,v) for v in range(1<<m)]
        assert sorted(p)==list(range(1<<m))
        if m==3:
            for a in range(1,8):
                polars = [p[a^b]^p[a]^p[b] for b in range(8)]
                assert [b for b,c in enumerate(polars) if c==0]==[0,a]
                assert len(null(polars,3))==1
    verify_h4()
    print("h4: Walsh magnitude 32, M-index 2")
    for n in (10,12,14,16,18):
        if n!=10:
            d=n-6
            masks,basis=SEEDS[n]
            for v in range(8):
                assert not null(matrix(d,masks[0]^comb(masks[1:],v)),d)
            size=algdim([matrix(d,m) for m in masks])
            assert size==d*d
            print(f"d={d}: all 8 matrices invertible, algebra dimension {size}")
        T=seed(n)
        c,i=verify_tensor(n,T)
        print(f"n={n}: {len(T)} terms, radical zero, centroid dimension {c}, "
              f"{i} idempotents")
    G,Q=block()
    c,i=verify_tensor(10,G,Q)
    print(f"Block: {len(G)} cubic and {len(Q)} coupling terms, radical zero, "
          f"centroid dimension {c}, {i} idempotents, coupling test passed")
