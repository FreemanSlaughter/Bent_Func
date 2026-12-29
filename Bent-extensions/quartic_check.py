"""Check restrictions from weights modulo four for the (14,6) case."""
from itertools import combinations
from quadratic14 import F, rank
N = 16384
allbits = (1<<N)-1
def times(tables):
    v=allbits
    for a in tables: v &= a
    return v
X=[sum(1<<i for i in range(N) if i>>j&1) for j in range(14)]
Y=[F(i) for i in range(N)]
out=[sum(1<<i for i,v in enumerate(Y) if v>>j&1) for j in range(6)]
def prod(mask):
    return times(t for i,t in enumerate(out) if mask>>i&1)
def moment(w, mon):
    return sum(((w&m).bit_count()%2)<<j for j,m in enumerate(mon))
trips=[times(c) for c in combinations(X,3)]
fours=[times(c) for c in combinations(X,4)]
five=[prod(63^(1<<j)) for j in range(6)]
top=rank(moment(t,fours) for t in five)
if top != 6: raise ArithmeticError(top)
print("Degree-ten rank of fivefold products",top,flush=True)
base=[moment(y&x,trips) for y in five for x in X]
target=moment(prod(63),trips)
Q4={m:[moment(prod(m)&x,trips) for x in trips] for m in range(64) if m.bit_count()==4}
def space(rows, start=None):
    e={} if start is None else start.copy()
    for r in rows:
        while r and r.bit_length() in e: r^=e[r.bit_length()]
        if r: e[r.bit_length()]=r
    return e
b=space(base)
print('pure cubic rank',len(b))
def linear(a,u):
    return [x^y for x,y in zip(a,u)]
def excluded(u,v):
    # Nonzero Pluecker coordinates decide which F_a F_b occur.
    # The coefficients of the 364 cubic monomials are our unknowns.
    pl=[(1<<i)|(1<<j) for i,j in combinations(range(6),2)
        if ((u>>i&1)&(v>>j&1))^((u>>j&1)&(v>>i&1))]
    i0=(u&-u).bit_length()-1
    j0=(v&-v).bit_length()-1
    if i0==j0: raise ArithmeticError("invalid plane")
    # The base equations annihilate the fivefold products times one input.
    E=b
    for i,j in combinations([j for j in range(6) if j not in (i0,j0)],2):
        pair=(1<<i)|(1<<j)
        terms=[Q4[m|pair] for m in pl if not m&pair]
        q=terms[0]
        for a in terms[1:]:q=linear(q,a)
        E=space(q,E)
        # Membership of the odd target in this homogeneous span is impossible.
        if len(E)==len(space([target],E)): return True
    return False
planes=[(u,v) for u in range(1,64) for v in range(1,64)
        if (u&-u)<(v&-v) and not u&(v&-v)]
count=sum(excluded(u,v) for u,v in planes)
print("Planes checked and excluded", len(planes), count)
if len(planes)!=651 or count!=651 or len(b)!=70: raise ArithmeticError(count)
