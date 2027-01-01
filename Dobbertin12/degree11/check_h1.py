"""Quadratic corrections to the indicator of v=0 on six bits."""
from collections import Counter

def word(m):
    return sum(1<<i for i in range(64) if i&m==m)

def span(v):
    r=[0]
    for y in v:
        r.extend([y^x for x in r])
    return r

def rk(v):
    return len(set(span(v))).bit_length()-1

linear=span([word(1<<i) for i in range(6)])
# Label v by bits 0,1,2 and u by bits 3,4,5.
delta=sum(1<<(8*i) for i in range(8))
cross=span([word((1<<i)|(8<<j)) for i in range(3) for j in range(3)])
classes=Counter()
for index,B in enumerate(cross):
    rows=[index >> (3*i)&7 for i in range(3)]
    # Any nonzero u quadratic part is u1 u2 up to basis and linear terms.
    for gamma in (0,1):
        f=delta^B^(gamma*word(24))
        m=min(min((f^l).bit_count(),64-(f^l).bit_count()) for l in linear)
        r=rk(rows)
        n=rk(rows+([1,2] if gamma else []))
        assert (m==8)==(r==0 and not gamma)
        assert (m==16)==(r==1 and not gamma)
        assert (m==20)==(gamma==1 and n==2)
        assert m in (8,16,20,24,28)
        classes[m]+=1 if not gamma else 7
assert sum(classes.values())==4096
print('Decomposable cubic quotient minima',sorted(classes.items()))
for b in (0,1):
    for l,e in enumerate(linear):
        g,h=l%8,l//8
        for B in (0,1):
            f=delta ^ (b*word(9)) ^ e ^ (B*((1<<64)-1))
            excess=f.bit_count()-(16 if b else 8)
            if h!=b: assert excess>=8
            if h>=2: assert excess>=16
            if h==b and g>=2: assert excess>=16
            if h==b and g<2 and B!=g: assert excess>=32
            if h==b and b==0 and g!=0: assert excess>=16
            f=delta ^ (b*word(24)) ^ e ^ (B*((1<<64)-1))
            excess=f.bit_count()-(20 if b else 8)
            if g: assert excess>=4
            if h>=4: assert excess>=12
            if not b and h: assert excess>=24
            if not h and not g and B: assert excess>=24
print('All rank-one cross term and rank-two internal term excesses verified.')
def vals(m):
    return sum(1<<i for i in range(32) if i&m==m)
all32=(1<<32)-1
lin=span([vals(1<<i) for i in range(5)])
aff=lin+[all32^q for q in lin]
t0=all32^vals(3)^vals(12)^vals(16)
assert min((a&t0).bit_count() for a in aff[1:])==6
assert max((a&b&t0).bit_count() for a in aff for b in aff if a not in (0,all32) and b not in (0,all32,a,a^all32))==6
quad=span([vals(m) for m in range(32) if m.bit_count()==2])
assert all((q^l).bit_count() not in range(1,12) or (
    (q^l).bit_count()==8 and min(((q^a)&t0).bit_count() for a in aff)>=2
) for q in quad for l in aff)
assert 112*608>33*2048 and 112*480>24*2048
print('Balanced rank-four index counts and Fourier thresholds verified.')
