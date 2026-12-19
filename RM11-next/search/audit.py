"""Verify search records with a direct affine-distance calculation."""
from collections import Counter
from pathlib import Path
import re

root = Path(__file__).parent
chunks = re.findall('"([A-F0-9]{64})"',(root/'orbit.cpp').read_text())
seed = [int(a+b,16) for a,b in zip(chunks[::2],chunks[1::2])]
assert len(seed)==3
n=2048
X=range(n)
basis=[sum(((x>>j)&1)<<x for x in X) for j in range(11)]
affine=[0]
for b in basis:
    affine.extend([x^b for x in affine])
affine.extend([x^((1<<n)-1) for x in affine])
assert len(affine)==len(set(affine))==4096

def truth(t):
    return sum((((seed[t]>>(x&511))&1)^(x>=512))<<x for x in X)

def check_table(table):
    distances=Counter((a^table).bit_count() for a in affine)
    d=min(distances)
    return (n-2*d,distances[d])

def autocorrelation(table):
    f=[1-2*((table>>x)&1) for x in X]
    return sorted(Counter(abs(sum(f[x]*f[x^a] for x in X)) for a in X).items())

for i in range(3):
    result=check_table(truth(i))
    assert result[0]==56
    print('Seed',i,'peak and multiplicity',result)

switch = sum(1<<(x+512*j) for x in [74,81,124,137,164,191,271,276,290,471,481,506] for j in [0,3])
for name,rounds,steps in [('hot',2520,75000),('cold',3360,45000),('near',1680,38000)]:
    records=[]
    counts=Counter()
    modes=Counter()
    best=(n,n)
    for line in (root/(name+'.txt')).read_text().splitlines():
        fields=line.split()
        if fields[0]=='trial':
            _,r,mode,t,dim,peak,count,acc=fields
            assert int(r)==sum(counts.values()) and int(acc)<=steps
            counts[int(peak)]+=1
            modes[int(mode)]+=1
            best=min(best,(int(peak),int(count)))
        elif fields[0]=='record':
            _,mode,t,r,step,d,peak,count,h=fields
            table=int(h,16)
            initial=truth(int(t))^(switch if name=='near' else 0)
            assert len(h)==512 and (table^initial).bit_count()==int(d)
            assert check_table(table)==(int(peak),int(count))
            records.append((int(peak),int(count),int(d),int(t),table))
        else:
            assert fields[0]=='total'
            _,a,b,c,p,m=map(int,['0']+fields[1:])
            assert (a,b,c,p,m)==(rounds,steps,rounds*steps,*best)
    assert min(records)[:2]==best
    expected={0,2,4,6} if name=='near' else set(range(7))
    assert set(modes)==expected and all(modes[i]==rounds//len(expected) for i in expected)
    print(name,'proposed moves',rounds*steps,'records checked',len(records))
    print('Best peak and multiplicity',best)
    print('Distribution of best peak by trial',sorted(counts.items()))
    p,m,d,t,w=min(records)
    if name=='cold':
        assert w==truth(0)^switch and p==56 and m==840
        raw=(root/'switched-996.txt').read_text().strip()
        assert len(raw)==n and all(x in '01' for x in raw)
        assert int(raw[::-1],2)==w
        print('Distance to starting seed',d)
        for label,z in [('Seed',truth(t)),('Candidate',w)]:
            print(label,'absolute autocorrelation',autocorrelation(z))
