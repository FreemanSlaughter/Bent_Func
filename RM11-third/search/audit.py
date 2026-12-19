"""Validate each recorded word independently and check the nine chosen shifts."""
from collections import Counter
from pathlib import Path
import re

root = Path(__file__).resolve().parent
if not __debug__:
    raise SystemExit('Enable assertions.')
chunks = re.findall(r'"([0-9A-F]{64})"', (root/'mixed.cpp').read_text())
assert len(chunks) == 6
seeds = [int(a+b,16) for a,b in zip(chunks[::2],chunks[1::2])]

def walsh(word,n):
    v = [1-2*((word >> i)&1) for i in range(n)]
    d = 1
    while d < n:
        for i in range(n):
            if i&d == 0:
                v[i],v[i+d] = v[i]+v[i+d],v[i]-v[i+d]
        d *= 2
    return list(map(abs,v))

peaks = [{x for x,a in enumerate(walsh(seed,512)) if a==28} for seed in seeds]
shifts = {}
for a,b in ((0,1),(0,2),(1,2)):
    pairs = sorted((sum((x^h) in peaks[b] for x in peaks[a]),h) for h in range(512))
    for j in (0,255,511):
        score,h = pairs[j]
        shifts[a,b,h] = score
total = near = records = 0
best = None
for line in (root/'mixed.txt').read_text().splitlines():
    field = line.split()
    a,b,h = map(int,field[1:4])
    if field[0]=='best':
        k,step,p,v = map(int,field[4:8])
        table = int(field[8],16)
        assert len(field[8]) == 512 and k<96 and step<50000
        w = walsh(table,2048)
        assert max(w) == p and w.count(p) == v
        assert best is None or (p,v) < best
        best = p,v
        records += 1
    else:
        assert field[0]=='summary'
        score,runs,steps,accepted,hits,p,v = map(int,field[4:])
        assert score == shifts.pop((a,b,h)) and (runs,steps)==(96,50000)
        assert (p,v)==best and (p<=56)==(hits>0)
        mask = sum(((x & h).bit_count() % 2) << x for x in range(512))
        g = seeds[b]^mask
        base = seeds[a]*(1+(1<<512)) + (g<<1024) + (((1<<512)-1-g)<<1536)
        if (a,b,h)==(0,2,258):
            assert (table^base).bit_count()==24
            assert int((root/'word996.hex').read_text(),16) == table
            assert (p,v)==(56,840)
            print('Absolute spectrum of word996.hex', sorted(Counter(walsh(table,2048)).items()))
            print('Changed positions', [i for i in range(2048) if (table^base)>>i&1])
            bits = [(table>>x)&1 for x in range(2048)]
            ac = Counter()
            for t in range(1,2048):
                d = [bits[x]^bits[x^t] for x in range(2048)]
                linear = sum((d[0]^d[1<<j])<<j for j in range(11))
                assert any(d[x] != (d[0]^((x&linear).bit_count()%2)) for x in range(2048))
                ac[abs(2048-2*sum(d))] += 1
            print('No nonzero affine derivative. Nonzero shifts by absolute autocorrelation',sorted(ac.items()))
        print(a,b,h,'overlap',score,'minimum peak',p,'peak count',v,
              'distance of record from seed',(table^base).bit_count())
        total += runs*steps
        near += hits
        best = None
assert not shifts and best is None
print('Proposals',total,'peak at most 56',near,'records checked',records)
