"""Explicit 58-variable cubic for Problem 5.2. No dependencies. Low bit first.
Run python3 example58.py to check the two 14-bit functions and write out
all nonzero ANF monomials of the 58-bit example (one per line on stdout).
Diagnostics go to stderr. The Lagrangian checks are in verify52.cpp.
"""
from itertools import combinations
from sys import stderr

COLS = (
    (2283,588,9246,923,15707,14713,9585,15231,11244,3706,8362,976,16300,12730),
    (6728,15910,4764,6617,10977,10110,9749,14500,2006,7447,3785,16367,5766,7626),
)
def mul(a,b):
    result=0
    for j in range(7):
        if b>>j & 1:
            result ^= a<<j
    for j in range(12,6,-1):
        if result>>j & 1:
            result ^= 131<<(j-7)
    return result

def transform(i,u):
    z=0
    for j,col in enumerate(COLS[i]):
        if u>>j & 1:
            z ^= col
    return z

def phi(i,u):
    z=transform(i,u)
    y=z & 127
    return ((z>>7) & mul(y,mul(y,y))).bit_count()&1

def q(a):
    return sum((a>>j)&(a>>(13-j))&1 for j in range(7))&1

def f(w):
    """Variable order A_1,U_1,A_2,U_2,t_1,t_2 (low to high)."""
    val=(w>>56)&(w>>57)&1
    for i in (0,1):
        a=(w>>(28*i))&16383
        u=(w>>(28*i+14))&16383
        t=(w>>(56+i))&1
        val ^= phi(i,u) ^ (q(a) if t else (a&u).bit_count()&1)
    return val

def butterfly(data,walsh):
    a=list(data)
    for j in range(14):
        for i in range(16384):
            if i&(1<<j):
                k=i^(1<<j)
                if walsh:
                    a[k],a[i]=a[k]+a[i],a[k]-a[i]
                else:
                    a[i]^=a[k]
    return a

def anf():
    """Sorted zero-based variable indices, one tuple per monomial."""
    terms=[(56,57)]
    for i in (0,1):
        b=28*i
        for j in range(14):
            terms.append((b+j,b+14+j))
            terms.append((b+j,b+14+j,56+i))
        for j in range(7):
            terms.append((b+j,b+13-j,56+i))
        c=butterfly([phi(i,u) for u in range(16384)],False)
        for mask,val in enumerate(c):
            if val:
                terms.append(tuple(b+14+j for j in range(14) if mask>>j&1))
    return sorted(terms,key=lambda t:(len(t),t))

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled.')
    for i in (0,1):
        assert len({transform(i,u) for u in range(16384)})==16384
        v=[phi(i,u) for u in range(16384)]
        assert {abs(x) for x in butterfly([1-2*t for t in v],True)}=={128}
        c=butterfly(v,False)
        assert max(u.bit_count() for u in range(16384) if c[u])==3
        mask=sum(c[(1<<a)|(1<<b)|(1<<d)]<<j
                 for j,(a,b,d) in enumerate(combinations(range(14),3)))
        print(f'phi_{i+1}, Walsh magnitude 128, cubic mask {mask:091x}',file=stderr)
    terms=anf()
    assert len(set(terms))==len(terms)
    for term in terms:
        print(*term)
    print(f'{len(terms)} monomials',file=stderr)
