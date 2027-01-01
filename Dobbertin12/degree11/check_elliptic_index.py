"""Proof by exact integer bounds for weight 1280, with J on four index bits."""
from itertools import combinations
from functools import lru_cache
import numpy as np

X = list(range(16))
T = [int(bool(x & 3)) ^ int((x & 12) == 12) for x in X]
P = np.array([[1 - 2*((x & y).bit_count() % 2) for y in X] for x in X],
             dtype=np.int32)
A0 = [x for x in X if T[x] == 0]
A1 = [x for x in X if T[x] == 1]
W = np.array([0,0,64,128,184,232])
mon = [3,5,6,9,10,12]
def polar(q):
    return sum((q[0] ^ q[m] ^ q[m & -m] ^ q[m ^ (m & -m)]) << i
               for i, m in enumerate(mon))
def qfun(c,x):
    return sum((c >> i) & 1 for i,m in enumerate(mon) if x & m == m) & 1
Q = [[qfun(c,x) for x in X] for c in range(64)]
sign = 1 - 2*np.array(Q, dtype=np.int32)
def span(dim):
    if dim == 4:
        yield X
    else:
        for p in combinations(X[1:],2**dim-1):
            if all(a ^ b in p for a,b in combinations(p,2)):
                yield [0,*p]
hyp = list(span(3))
@lru_cache(None)
def half_ranks(u):
    # Evaluate rank via peak Walsh magnitude.
    s = np.max(abs(sign[:,u] @ P[list(u)]), axis=1)
    return np.array([(len(u)//int(v)).bit_length()-1 for v in s])

def toggles(j):
    out = []
    for t in X:
        h = [(x == j) ^ ((x^t) == j) ^ (T[x] & (T[x] ^ T[x^t])) for x in X]
        c = polar(h)
        g = [a ^ b for a,b in zip(h,Q[c])]
        assert all(g[0]^g[x]^g[y]^g[x^y] == 0 for x in X for y in X)
        out.extend([c,c^polar(T)])
    return np.array(out)[:,None] ^ np.arange(64)[None,:]
shift = [toggles(j) for j in X]

def profiles(k,V):
    groups = []
    for x in X:
        if all(x not in c for c in groups):
            groups.append([x ^ y for y in V])
    S = np.zeros(64,dtype=np.int32)
    for H in hyp:
        U = tuple(sorted(set(H) & set(V)))
        e = 3-(len(U).bit_length()-1)
        S += W[k+e+half_ranks(U)]
    for j in X:
        L = S[shift[j]].sum(axis=0)
        f = sign.copy()
        f[:,j] *= -1
        def spectra(indices):
            return np.concatenate([abs(f[:,s] @ P[s]) for H in groups
                          if (s:=[y for y in H if y in indices])],axis=1)
        h = 384-(64>>k)*spectra(A0).max(axis=1)
        spec = -np.sort(-spectra(A1),axis=1)*(128>>k)
        for m, l, row in zip(h,L,spec):
            vals, mult = np.unique(row[row>0], return_counts=True)
            yield int(m), int(l), tuple((int(v),int(n)*4**k)
                               for v,n in zip(vals[::-1],mult[::-1]))

def check(m,L,spec):
    assert sum(v*v*n for v,n in spec) == 2048*1280
    gap = 10**9
    for b in [0,*range(64,410)]:
        den = 960-b
        a = max(0, (8*L-2048*b-m*den+2*den-1)//(2*den))
        assert den*(2*a+m)+2048*b >= 8*L
        D1 = 7*128+12*b+192*(b==0)
        cost = 7*m+16+12*a+D1
        # slots in 32nds, S in 32nds, budgets in 256ths
        left, total = 32*1012+D1, 0
        for v,n in spec:
            take = min(left,32*n)
            total += take*v
            left -= take
        slack = 256*cost - min(256*5824,256*64+total)
        assert slack > 0, (m,L,spec,b,a,cost,slack)
        gap = min(gap,slack)
    return gap

def check_larger(k,r,V):
    # 3 or more occupied J cells. Interpolation bound, in twelfths.
    counts = sorted(sum(T[x^y] for y in V) for x in X)[::len(V)]
    m = 384-(64>>k)*(len(V)-min(counts))
    upper = 12*64
    for n in counts:
        t = max(t for t in range(n+1) if t%2 == n%2 and t*t <= n)
        upper += 256*(1<<k)*(12*t + (12*(n-t*t))//(2*t+2))
    for nj in range(3,17,2):
        extra = 0
        if k>=2:
            extra = 8*min(10,16-nj)
        if (k,r,nj)==(1,4,3):
            extra = 32
        assert 12*(7*(nj*128+m)+16+12*extra)>min(12*5824,upper)

if __name__ == '__main__':
    for k in range(4):
        for r in range(min(4,7-2*k)+1):
            seen = set()
            count = 0
            for V in span(4-r):
                check_larger(k,r,V)
                for p in profiles(k,V):
                    count += 1
                    seen.add(p)
            print(k, r, count, len(seen), min(check(*p) for p in seen)/256, flush=True)
