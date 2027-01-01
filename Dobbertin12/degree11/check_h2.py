"""Quotient by the quadratic parts of translations of v(ab+cd)."""
from collections import Counter
pairs=[m for m in range(64) if m.bit_count()==2]
# Remove va,vb,vc,vd,cd. The last generator is ab+cd.
reps=[m for m in pairs if m not in (3,5,9,17,24)]
assert len(reps)==10

def word(m):
    return sum(1<<i for i in range(64) if i&m==m)

def span(v):
    r=[0]
    for y in v:
        r.extend([y^x for x in r])
    return r

h=word(7)^word(25)
linear=span([word(1<<i) for i in range(6)])
mins=Counter()
for q in span([word(m) for m in reps]):
    weights=[(h^q^l).bit_count() for l in linear]
    a,b=min(weights),64-max(weights)
    mins[min(a,b)] += 1
    if not q:
        assert a==12 and b==28
        assert weights[:2]==[12,20]
        assert min(weights[2:])==28 and max(weights[2:])==36
    else:
        assert min(a,b)>=16
        if min(a,b)==16:
            assert max(a,b)>=24
            # We may choose either constant as part of the representative.
assert mins=={12:1,16:11,20:255,24:751,28:6}
print('Weights modulo translations',sorted(mins.items()))
