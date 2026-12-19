"""Exact extended-affine stabilizer sizes for both representatives."""
from collections import Counter
from math import prod
from verify_catalog import truth

ORDER = [9,10,6,0,3,1,4,2,5,7,8]
REPS = [(1960,102583039),(694,245250177)]

def linear_table(columns):
    result = [0]
    for a in columns:
        result += [x^a for x in result]
    return result

def colors(F):
    c = [abs(sum(a*F[x^h] for x,a in enumerate(F))) for h in range(2048)]
    labels = {}
    out = []
    for h in range(2048):
        histogram = Counter((v,c[x^h]) for x,v in enumerate(c))
        key = c[h],tuple(sorted(histogram.items()))
        out.append(labels.setdefault(key,len(labels)))
    assert len(labels)==18
    return out

def compatible(c):
    source = linear_table([1<<i for i in ORDER])
    targets = [[v for v in range(2048) if c[v]==c[1<<i]] for i in ORDER]
    stages = [0]*12
    def extend(k,images):
        stages[k] += 1
        if k==11:
            table = [0]*2048
            for x,y in zip(source,images):
                table[x]=y
            assert len(set(table))==2048
            yield table
            return
        for t in targets[k]:
            for j,y in enumerate(images):
                if c[y^t]!=c[source[len(images)+j]]:
                    break
            else:
                yield from extend(k+1,images+[y^t for y in images])
    yield from extend(0,[0])
    print('Partial linear maps by dimension',stages)
    assert stages==[1,3,6,42,84,168,504,504,252,252,252,252]

def key(f):
    line = linear_table([f[0]^f[1<<j] for j in range(11)])
    return bytes(v^f[0]^a for v,a in zip(f,line))

def check(pair):
    F = truth(*pair)
    c = colors(F)
    f = [int(v<0) for v in F]
    shifts = {}
    for b in range(2048):
        signature = key([f[x^b] for x in range(2048)])
        assert signature not in shifts
        shifts[signature] = b
    counts = Counter()
    for A in compatible(c):
        signature = key([f[y] for y in A])
        if signature in shifts:
            b = shifts[signature]
            counts[b]+=1
    print('Representative',pair,'matching shifts',sorted(counts.items()))
    assert counts=={0:63,512:63,1024:63,1536:63}
    return sum(counts.values())

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    order = 4096*2048*prod(2048-(1<<i) for i in range(11))
    sizes = [check(p) for p in REPS]
    print('Stabilizers',*sizes)
    print('Total number of words in the two orbits',sum(order//m for m in sizes))
