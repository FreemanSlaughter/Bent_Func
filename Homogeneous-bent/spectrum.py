"""Full ANF and Walsh checks. Requires Python 3.10+ and NumPy >=1.22.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import combinations
from math import comb
import numpy as np

def check(a):
    if not a:
        raise ArithmeticError("Spectrum check failed")

def exhaustive(k, degree, evaluate, label):
    q = 1 << k
    x = np.arange(q)
    f = np.empty((q, q), dtype=np.int32)
    for b in range(q):
        f[b] = evaluate(x,b)
    f = f.ravel()
    check(np.all((f == 0) | (f == 1)))
    walsh = 1 - 2 * f
    for j in range(2*k):
        step = 1 << j
        a = f.reshape(-1, 2, step)
        a[:, 1] ^= a[:, 0]
        w = walsh.reshape(-1, 2, step)
        u, v = w[:, 0].copy(), w[:, 1]
        w[:, 0] = u + v
        w[:, 1] = u - v
    support = np.flatnonzero(f)
    check(len(support) and all(int(i).bit_count()==degree for i in support))
    check(np.all(np.abs(walsh) == q))
    print(f"{label}: {len(support)} monomials, all degree {degree}. "
          f"Walsh +{q} at {np.count_nonzero(walsh > 0)} inputs, "
          f"-{q} at {np.count_nonzero(walsh < 0)} inputs.")

def mat(columns):
    out = [0]
    for c in columns:
        out += [x ^ c for x in out]
    return out

def cubic():
    parity = np.array([v.bit_count()%2 for v in range(32)])
    z = mat([3,6,12,24,17])
    def table(triples,cols):
        t = [sum(1<<int(j) for j in s) for s in triples.split()]
        h = np.array([sum(v&m==m for m in t)%2 for v in range(32)])
        g = mat(cols)
        def evaluate(x,b):
            y = x ^ z[b]
            return h[y] ^ parity[y & g[b]]
        return evaluate
    u = table('012 023 034 124 134', [4,17,1,3,8])
    v = table('014 023 123 124 234', [16,24,19,4,2])
    for i, f in enumerate((u,v,lambda x,b: u(x,b)^v(x,b)),1):
        exhaustive(5,3,f,f"Cubic component {i}")

def quintic():
    def mask(B):
        return sum(1<<i for i in B)
    Z = [mask([(j+i)%11 for i in (0,1,2,4,5,7)]) for j in range(11)]
    M = [2047 ^ z for z in Z]
    check(all((u&v).bit_count()==3 for u,v in combinations(Z,2)))
    def H(y):
        return sum(comb((y&s).bit_count(),5) for s in [2047]+Z+M) % 2
    z, m = mat(Z), mat(M)
    check(len(set(m))==2048)
    t = np.array([H(y) for y in range(2048)])
    parity = np.array([v.bit_count()%2 for v in range(2048)])
    def evaluate(x,b):
        y = x ^ z[b]
        return t[y] ^ parity[y & m[b]]
    exhaustive(11,5,evaluate,"Quintic on 22 inputs")

if __name__ == "__main__":
    cubic()
    quintic()
