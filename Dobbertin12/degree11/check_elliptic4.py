"""Seven internal coordinates for rank four of weight 1280. Input is the n=7 rows of the trilinear orbit table."""
from collections import Counter
from functools import lru_cache,reduce
from itertools import combinations
from operator import xor
from pathlib import Path
import sys

def xsum(items):
    return reduce(xor,items,0)

def span(rows):
    vs=[0]
    for r in rows:
        vs += [v^r for v in vs]
    return vs

def basis(rows):
    pivots=[]
    for x in rows:
        for r in pivots:
            x=min(x,x^r)
        if x:
            pivots.append(x)
    return pivots

@lru_cache(None)
def word(m):
    return sum(1<<i for i in range(128) if i&m==m)

linears=span(word(1<<i) for i in range(7))
def lower_bound(mon):
    # Degree-five and six ANF coefficients indexed by the complementary sets.
    d=xsum(1<<(127^(a|b)) for a,b in combinations(mon,2) if (a|b).bit_count()>=5)
    first=[(d>>(1<<i))&1 for i in range(7)]
    rows=[sum(v<<i for i,v in enumerate(first))]
    for i in range(7):
        row=first[i]<<7
        for j in range(7):
            e=first[i] if i==j else first[i]^first[j]^((d>>((1<<i)|(1<<j)))&1)
            row |= e<<j
        rows.append(row)
    rank=len(basis(rows))
    return rank if rows[0] or not rank else rank+2

def table(h):
    contractions=basis(xsum(1<<(m^(1<<i)) for m in h if (m>>i)&1) for i in range(7))
    pairs=[m for m in range(128) if m.bit_count()==2]
    rest=basis(contractions+[1<<m for m in pairs])[len(contractions):]
    assert len(rest)+len(contractions)==21
    for index,correction in enumerate(span(rest)):
        mon=h+[m for m in pairs if (correction>>m)&1]
        f=xsum(map(word,mon))
        weights=[(f^l).bit_count() for l in linears]
        yield index,min(min(weights),128-max(weights)),lower_bound(mon),weights

def verify(h):
    hs = tuple(h)
    pairs=Counter()
    low=set()
    free=set()
    for index,m,p,ws in table(h):
        pairs[m,p]+=1
        if hs==(76,82,97):
            assert (index==0 and (m,p)==(28,8) and ws[:1]==[28] and ws[64]==36
                    and all(60<=w<=68 for i,w in enumerate(ws) if i not in (0,64))) or (index!=0 and m>=40 and p>=4)
        elif hs==(35,76,81):
            assert (m>=32 and p>=6) or (m>=36 and p>=4) or (m>=44 and p>=2)
            if m==32:
                assert index==0 and max(ws)<=72
        elif hs==(35,70,73):
            assert (m>=32 and p>=4) or m>=48
            if m==32:
                low.add(index)
                u=32*((index>>14)&1)
                assert ws[u]==32 and all(48<=w<=80 for j,w in enumerate(ws) if j!=u)
            else:
                assert m>=40
            if not p:
                free.add(index)
        else:
            assert m>=36 and p>=2
    if hs==(35,76,81):
        assert sum(c for (m,p),c in pairs.items() if m==32)==1
        assert sum(c for (m,p),c in pairs.items() if m==36)==8
    if hs==(35,70,73):
        assert len(low)==7 and len(basis(low))==6 and 0 in low
        assert len(free)==8 and len(basis([v^min(free) for v in free]))==3
        for four in combinations(low,4):
            flat=set(four) | {xsum(s) for s in combinations(four,3)}
            assert len(flat&free)<2
        assert all((a^b^c^d)!=0 for a,b in combinations(low,2) for c,d in combinations(free,2))
    print(h, 'minimum', min(m for m,p in pairs), 'quotients',sum(pairs.values()),'minimum active cost',min(2*p for m,p in pairs))

def index_facts():
    # Elliptic T=x1 x2+x1+x2+x3 x4.
    x=[sum(1<<a for a in range(16) if (a>>i)&1) for i in range(4)]
    a0=65535^x[0]^x[1]^(x[0]&x[1])^(x[2]&x[3])
    assert a0.bit_count()==6
    distributions=[{(6,)},{(2,4)},{(0,2,2,2),(1,1,1,3)},{(0,0,0,1,1,1,1,2)},{(0,)*10+(1,)*6}]
    mins=[296,288,276,264,232]
    for d in range(5):
        for counts in distributions[d]:
            size=16>>d
            total=sum(min(n*m+2*(size-n)*p for m,p in [(32,6),(36,4),(44,2)]) for n in counts)
            assert total>=mins[d]
        for rows in combinations(span(x)[1:],d):
            if len(basis(rows))!=d:
                continue
            blocks=[65535]
            for r in rows:
                blocks=[b&s for b in blocks for s in [r,r^65535]]
            assert tuple(sorted((b&a0).bit_count() for b in blocks)) in distributions[d]
    print('All index class counts verified.')

if __name__=="__main__":
    orbit_file=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('orbits.txt')
    reps=[list(map(int,line.split()[2:])) for line in orbit_file.read_text().splitlines() if line.startswith('7 ')]
    assert len(reps)==12
    kept=[[],[67],[70,73],[35,76]]
    assert all(h in reps for h in kept)
    for h in reps:
        if h not in kept:
            verify(h)
    index_facts()
