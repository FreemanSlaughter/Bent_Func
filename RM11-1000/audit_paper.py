"""Independent TeX-to-spectrum check. Reads TeX data without executing it.

Uses no imports from the other verification programs. Computes every affine
distance from the two plain-bit tables and directly compares all Walsh entries
with those predicted by the projective line sums, including their signs.
"""
from collections import Counter
from pathlib import Path
import re
if not __debug__:
    raise SystemExit("Assertions must be enabled")
d = Path(__file__).resolve().parent
source = (d/'radius.tex').read_text()
hx = ''.join(re.findall('"([0-9a-f]{64})"',source))
assert len(hx)==512
assert hx==(d/'word1000.hex').read_text().strip()
G=range(2048)
def parity(a):return a.bit_count()%2
def sign(a):return (-1)**parity(a)
def showhist(h):return sorted(Counter(h).items())
def digits(a):return (a&7,a>>3&7,a>>6&7)
def mul(a,b):
    v=(a if b&1 else 0)^(2*a if b&2 else 0)^(4*a if b&4 else 0)
    for bit in [4,3]:
        if (v>>bit)&1:v^=0b1011 << (bit-3)
    assert v<8
    return v
def tr(a):
    c=mul(a,a)
    t=a^c^mul(c,c)
    assert t in (0,1)
    return t
def bil(p,q):
    a,b,c=p
    u,v,w=q
    return mul(a,v)^mul(b,u)^mul(c,w)
def times(a,p):
    return tuple(mul(a,x) for x in p)
P={digits(x) for x in range(1,512) if next(u for u in digits(x)[::-1] if u)==1}
assert len(P)==73
rep={times(t,p):p for t in range(1,8) for p in P}
assert len(rep)==511
def R(p):
    a,b,c=p
    return rep[b,a^b,c]
def D(p):
    return rep[tuple(mul(t,t) for t in p)]
def J(B):
    a,b,c,d=B
    return a,d,b,c
def addr(q):return q[0]+8*q[1]+64*q[2]
L={p:{q for q in P if bil(p,q)==0} for p in P}
for p in P:
    assert len(L[p])==9
    assert R(R(R(p)))==D(D(D(p)))==p
    assert D(R(p))==R(D(p))
    assert L[R(p)]==set(map(R,L[p]))
    assert L[D(p)]==set(map(D,L[p]))
    for q in P-{p}:assert len(L[p]&L[q])==1
def fourfold(B):return tuple(map(sum,zip(*B)))
def H(t):return tuple(sum(sign(a&s)*x for s,x in enumerate(t)) for a in range(4))
rows=re.findall(r'\\texttt\{(\d{3})\} & (\d) & \\texttt\{([+-]{4})\} & \$\(([-0-9,]+)\)\$ & \$\(([-0-9,]+)\)\$',source)
assert len(rows)==13
B={}
checks=[]
freq=Counter()
for pts,m,s,c,h in rows:
    p=tuple(map(int,pts))
    assert p in P
    t=tuple(1 if k=='+' else -1 for k in s)
    c,h=[tuple(map(int,z.split(','))) for z in (c,h)]
    checks.append((p,c,h))
    assert H(c)==h
    orbit=set()
    for i in range(3):
        for j in range(3):
            if p in B:assert p in orbit and B[p]==t
            orbit.add(p)
            B[p]=t
            p,t=R(p),J(t)
        p=D(p)
    assert len(orbit)==int(m)
    freq.update([8*x for x in h]*(7*int(m)))
assert B.keys()==P
A=(1,-1,-1,-1)
assert fourfold(B.values())==A
freq.update(8*x for x in H(A))
assert freq=={-48:882,-16:106,16:150,48:910}
assert all(fourfold(B[q] for q in L[p])==c for p,c,h in checks)
print('TeX orbits and incidence rows OK',sorted(freq.items()))
# Convert the trace-pairing frequency to the integer dot-product index.
def slope(z):
    return sum(tr(bil(digits(z),digits(1<<i)))<<i for i in range(9))
assert set(map(slope,range(512)))==set(range(512))
for variant in ['word1000','word1000-alt']:
    f=list(map(int,''.join((d/(variant+'-bits.txt')).read_text().split())))
    assert len(f)==2048 and set(f)=={0,1}
    assert (d/(variant+'.hex')).read_text().strip()=='%0512x'%sum(v<<x for x,v in enumerate(f))
    W=[]
    Dists=[]
    for a in G:
        dist=sum(f[x]^parity(x&a) for x in G)
        Dists.extend((dist,2048-dist))
        W.append(2048-2*dist)
    print(variant,'weight',sum(f),'spectrum',showhist(W),'distances',showhist(Dists))
    assert Counter(Dists)=={1000:1792,1016:256,1032:256,1048:1792}
    assert sum(W)==2048 and sum(w*w for w in W)==2048**2
    # Each ANF coefficient is the parity of the inputs supported
    # on a subset of that monomial's variable set.
    anf=[sum(f[i] for i in G if (i&x)==i)%2 for x in G]
    autoc=[2048-2*sum(f[x]^f[x^a] for x in G) for a in range(1,2048)]
    marks={a for a in G if abs(W[a])==16}
    hits=[sum(parity(a&x)==b for x in marks) for a in range(1,2048) for b in [0,1]]
    print('Degree',max(x.bit_count() for x in G if anf[x]),'zero autocorrelation count',autoc.count(0),'marks',len(marks),'minimum count',min(hits),'multiplicity',hits.count(min(hits)))
    assert sum(f)==1032 and max(x.bit_count() for x in G if anf[x])==7
    assert len(marks)==256 and min(hits)==48 and hits.count(48)==7
    assert autoc.count(0)==(696 if variant=='word1000' else 738)
    def vec(q):
        return tuple((-1)**f[addr(q)+512*s] for s in range(4))
    B2={p:vec(p) for p in P}
    if variant=='word1000':
        assert B2==B
        assert Counter(W)==freq
    A2=vec((0,0,0))
    assert all(vec(q)==B2[rep[q]] for q in rep)
    C={p:fourfold(B2[q] for q in L[p]) for p in P}
    S=fourfold(B2.values())
    assert A2==S==A
    for z in range(512):
        t=tuple(a+7*b for a,b in zip(A2,S)) if z==0 else tuple(a-b+8*c for a,b,c in zip(A2,S,C[rep[digits(z)]]))
        assert H(t)==tuple(W[slope(z)+512*s] for s in range(4))
    print('All 2048 entries by projective plane OK')

# Arithmetic of the upper bound, after normalization in the paper.
# This checks the allowed residues and each chord inequality, leaving
# the translation and character orthogonality steps to the proof.
for modulus, residue in ((4,0), (8,2), (8,6)):
    values = [w for w in range(-46,47) if w%modulus==residue]
    lo, hi = min(values), max(values)
    assert all(w*w <= (lo+hi)*w-lo*hi for w in values)
    upper = abs(lo+hi)-lo*hi
    assert upper==1936 and upper<2048
    print("Residue",residue,"mod",modulus,"endpoints",lo,hi,"mean square <=",upper)
