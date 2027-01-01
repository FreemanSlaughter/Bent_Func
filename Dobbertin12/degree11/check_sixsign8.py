"""A six-bit quartic sign on a hyperbolic quadric's one-set."""
from collections import Counter
def mono(u):
    return sum(1<<i for i in range(64) if i&u==u)

T=mono(3)^mono(12)^mono(48)
C=mono(15)^mono(51)^mono(60)
basis={}
for u in range(64):
    if u.bit_count()>3:continue
    r=mono(u)
    while (t:=(r&~T).bit_length()) in basis:
        r^=basis[t]
    if t:basis[t]=r
assert len(basis)==35 and T.bit_count()==28
for i in range(64):
    if T>>i&1:continue
    a=C^(1<<i)
    while (t:=(a&~T).bit_length()) in basis:
        a^=basis[t]
    assert not t
    s=Counter(abs(sum((-1)**((x&b).bit_count()+(a>>x&1))
                      for x in range(64) if T>>x&1)) for b in range(64))
    assert s=={2:56,14:8}
print('Six-bit hyperbolic, all 36 singleton positions, rank',len(basis),'absolute spectrum',s)

# Elliptic section with one error. Fix its position at zero by an isometry.
T ^= mono(1)^mono(2)
basis={}
ker=[]
for u in range(64):
    if u.bit_count()>3:continue
    r=mono(u)
    while (t:=(r&~T).bit_length()) in basis:
        r^=basis[t]
    if t:basis[t]=r
    else:ker.append(r)
assert len(basis)==27 and T.bit_count()==36
a=C^1
while (t:=(a&~T).bit_length()) in basis:
    a^=basis[t]
assert not t
words=[a]
span={}
for v in [T]+[T&mono(1<<i) for i in range(6)]+ker:
    while (t:=v.bit_length()) in span:
        v^=span[t]
    if t:
        span[t]=v
        if len(span)>7:words+=[z^v for z in words]
assert len(words)==256
E1={2:30,6:22,10:10,14:2}
E2={2:54,14:9,18:1}
H={2:56,14:8}
for v in words:
    s=Counter(abs(sum((-1)**((x&b).bit_count()+(v>>x&1))
                      for x in range(64) if T>>x&1)) for b in range(64))
    assert s==E1 or s==E2
print("Elliptic singleton, all",len(words),"classes verified.")
from itertools import product
def av(D,p):
    return sum(p[i]*v for i,v in D.items())
def cost(a,b,c):
    return max(4*max(a,b,c),2*(a+b+c))
p={2:0,6:4,10:20,14:36,18:52}
h={2:20,14:56}
for a,b,c in product(p,p,h):
    assert cost(a,b,c)<=p[a]+p[b]+h[c]
assert 2*max(av(E1,p),av(E2,p))+av(H,h)==2320
p={2:0,6:8,10:24,14:40,18:56}
for a,b,c in product(p,p,range(2,37,4)):
    assert cost(a,b,c)<=p[a]+p[b]+15+c*c//4
e=max(av(E1,p),av(E2,p))
print("Three or five errors, absolute sums bounded by",2320,2*e+64*15+16*28,e+av(H,p)+64*15+16*36)
assert max(2*e+64*15+16*28,e+av(H,p)+64*15+16*36)<2448
# Three inactive errors on a hyperbolic section.
from itertools import combinations
T=mono(3)^mono(12)^mono(48)
def fwht(s):
    if len(s)==1:return s
    a,b=fwht(s[::2]),fwht(s[1::2])
    return [i+j for i,j in zip(a,b)]+[i-j for i,j in zip(a,b)]
# Construct each representative as the xor of three singletons' representatives.
basis={}
for u in range(64):
    if u.bit_count()>3:continue
    r=mono(u)
    while (t:=(r&~T).bit_length()) in basis:r^=basis[t]
    if t:basis[t]=r
reps=[]
for i in range(64):
    if T>>i&1:continue
    a=C^(1<<i)
    while (t:=(a&~T).bit_length()) in basis:a^=basis[t]
    assert not t
    reps.append(a)
for a,b,c in combinations(reps,3):
    v=a^b^c
    s=list(map(abs,fwht([(-1)**(v>>x&1)*(T>>x&1) for x in range(64)])))
    assert max(s)<=14 and sum(s)<=288
print('Hyperbolic three errors, all 7140 triples verified.')
