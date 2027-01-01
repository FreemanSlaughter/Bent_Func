"""Build the phase cover and the 49 primary cuts. See phase_tri704.md."""
from functools import cache
from itertools import permutations
from pathlib import Path
from random import Random
import sys

import numpy as np
import check_high656hi as H
from check_680 import check_rank
from check_triples704 import model, new, profile

X = np.arange(2048)
I = [1 << i for i in range(11)]
large = {40:67, 46:67, 54:73, 55:67, 56:67, 57:73, 66:67}


def act(v, d):
    """Apply a change of covectors to a mask."""
    a = 0
    while d:
        b = d & -d
        a ^= v[b.bit_length()-1]
        d ^= b
    return a


def comp(a, b):
    return [act(a, i) for i in b]


def solve(vec, z):
    """Give one solution, also a kernel basis when z is zero."""
    rows = {}
    null = []
    for i,b in enumerate(vec):
        t = 1 << i
        while b and b.bit_length() in rows:
            w,r = rows[b.bit_length()]
            b ^= w
            t ^= r
        if b:
            rows[b.bit_length()] = b,t
        else:
            null.append(t)
    u = 0
    while z:
        if z.bit_length() not in rows:
            return
        w,r = rows[z.bit_length()]
        z ^= w
        u ^= r
    yield u
    if not u:
        yield from null


@cache
def wedge(a,b):
    y = 0
    for i,x in enumerate(I[:6]):
        for j in I[:i]:
            if bool(a&x)*bool(b&j) != bool(a&j)*bool(b&x):
                y ^= 1 << (x+j)
    return y


def group(j, A, d):
    """Find changes of coordinates preserving the primary section and cubic part."""
    l = len(d)
    P = {act(d,i) for i in range(1 << l)}
    GL = [list(u) for u in permutations(range(1,8),3) if u[0]^u[1]^u[2]]
    C = [v^64 for v in A if v&64 and v.bit_count()==3 and v<128]
    B = I.copy()
    flag = large[j]
    if j == 40:
        B[1] ^= 8
    if j == 46:
        B[0] ^= 8
        B[1] ^= 16
    G = []
    for a in GL:
        for b in GL:
            for sw in (0,1):
                H0 = a+[x<<3 for x in b] if not sw else [x<<3 for x in b]+a
                m = [act(H0,i) for i in d]
                if any(i not in P for i in m):
                    continue
                h = H0+I[6:]
                if any(act(comp(B,h),B[r])&~flag for r in range(6) if flag>>r&1):
                    continue
                # The slope basis change dictates the dual action on the z coordinates.
                for i in range(l):
                    h[7+i] = sum(128<<r for r in range(l) if next(solve(m,d[r]))>>i&1)
                z = 0
                for p in C:
                    z ^= (1<<p) ^ wedge(act(h,p&-p), act(h,p^(p&-p)))
                # Correct the change of cross terms using u shears and z translations.
                cols = []
                for i in range(6):
                    k = i//3*3
                    r = i%3
                    cols.append(wedge(h[k+(r+1)%3],h[k+(r+2)%3]))
                cols += [wedge(x,y) for x in m for y in I[:6]]
                for t in solve(cols,z):
                    g = h.copy()
                    for i in range(6):
                        if t>>i&1:
                            g[i] ^= 64
                    for i in range(l):
                        g[7+i] ^= t>>(6+6*i)&63
                    if g != I:
                        G.append(g)
                    if H0 != I[:6]:
                        break
    for i in range(7,11):
        h = I.copy()
        h[i] ^= 64
        G.append(h)
    if l == 2:
        for i in (9,10):
            h = I.copy()
            h[i] ^= I[19-i]
            G.append(h)
            for k in range(2):
                h = I.copy()
                h[i] ^= d[k]
                h[7+k] ^= I[19-i]
                G.append(h)
    return B, G, flag


def image(h):
    return sum(H.par(X&i)<<j for j,i in enumerate(h))


def extended(j, T, a, slopes):
    B,G,flag = group(j,a,slopes)
    assert comp(B,B) == I
    T = T[image(B)]
    a = H.anf(T)
    moves = []
    for g in G:
        h = comp(B,comp(g,B))
        assert h[6] == 64 and all(not (h[i]&~flag) for i in range(11) if flag>>i&1)
        w = image(h)
        assert len(set(w)) == 2048
        # Compute the offset directly, dropping possible affine terms.
        t = H.anf(T^T[w])
        assert all(x&64 and x.bit_count() <= 2 for x in t)
        moves.append(h+[sum(x^64 for x in t)])
    if len(moves) > 512:
        Random(184).shuffle(moves)
    print('Extended', j, len(moves), flag, flush=True)
    with open('ag'+str(j)+'.in','w') as f:
        print(11,len(a),*a,len(moves),*sum(moves,[]),0,file=f)
    with open('gen'+str(j)+'.in','w') as f:
        print(11,len(a),*a,0,0,file=f)
    return T,B


def prepare(n):
    i = int(n)
    assert i in new
    d,a = model(i)
    k,slopes,_ = profile(d,a)
    T = sum(((X&m)==m).astype(int) for m in a)%2
    t = T[:1<<d]
    assert np.array_equal(T,np.tile(t,2048//len(t)))
    H.W = int(T.sum())     # reference weight only, the phase budget always uses 704
    assert T[(X&64)==0].sum() == 224 and H.W != 448
    if i in large:
        assert d == 11
        T,B = extended(i,T,a,slopes)
    else:
        B = I
        H.write_model(n,t)
        file = Path('gen'+n+'.in')
        e,r,*v = map(int,file.read_text().split())
        assert e == d and a == v[:r]
        moves = np.array(v[r+1:-1]).reshape(-1,d)
        moves = moves[moves[:,6] == 64]
        with file.open('w') as f:
            print(d,r,*a,len(moves),*moves.ravel(),0,file=f)
    with open('c'+n,'w') as f:
        for x in range(1,8):
            for y in range(8,64,8):
                print(act(B,x),act(B,y),64,3,file=f)
    e,A,get,top = H.prepare(n)
    assert e == d and len(A) == 49 and A.sum(0).max() == 16
    assert k in (0,1)
    check_rank(T,2*k)
    p = get(0)
    M = np.stack([(get(1<<j)^p)[:,0] for j in range(56)],axis=1)
    for j in range(55):
        assert np.all((get(1<<j)^p) == M[:,j,None])
    with open('h'+n,'w') as f:
        print(d,16,312 if k else 310,240 if k else 144,49,len(H.sj.weights),file=f)
        print(*H.sj.weights,file=f)
        print(*H.E.Y.ravel(),file=f)
        for u,v in zip(p,M):
            print(*u,*v,file=f)
        print(*T,file=f)


if __name__ == '__main__':
    for n in sys.argv[1:]:
        prepare(n)
