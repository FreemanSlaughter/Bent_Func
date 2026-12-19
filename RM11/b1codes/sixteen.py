"""Check all supplied separating inequalities for the 16-point models."""
from collections import Counter
from pathlib import Path
from models16 import q, models, points

def verify(Y, i, vector):
    """Bound the scalar product with every sum of 32 distinct rows."""
    assert len(vector) == 16
    target = 14 * sum(vector)
    values = [sum(a*b for a,b in zip(row,vector)) for row in Y]
    if i == -1:
        bound = sum(sorted(values)[-32:])
    else:
        target -= 40 * vector[i]
        plus = [v for v,row in zip(values,Y) if row[i]==1]
        minus = [v for v,row in zip(values,Y) if row[i]==-1]
        bound = sum(sorted(plus)[-3:]) + sum(sorted(minus)[-29:])
    assert target > bound
    return target-bound

def check(weights):
    margins = []
    totals = []
    for size in (6,10):
        counts = Counter()
        for labels, reps in models(size):
            counts['orbits'] += 1
            if labels is None:
                continue
            counts['distinct'] += 1
            E = points(labels)
            Y = [[1-2*q(x^e) for e in E] for x in range(1024)]
            counts['marked'] += len(reps)
            proofs = 0
            for i in [-1] + list(reps):
                key = tuple(labels), i
                if key in weights:
                    margins.append(verify(Y, i, weights.pop(key)))
                    counts['excluded_empty' if i == -1 else 'excluded_marked'] += 1
                    proofs += 1
            counts['excluded_all'] += (proofs == len(reps)+1)
        totals.append(counts)
        print("Odd multiplicities", size, sorted(counts.items()))
    assert not weights
    print("Checked",len(margins),"strict inequalities. Smallest margin",min(margins))
    return totals

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable Python assertions')
    weight_map = {}
    for line in Path(__file__).with_name('sixteen.txt').read_text().splitlines():
        numbers = list(map(int,line.split()))
        assert len(numbers)==33
        key = tuple(numbers[:16]), numbers[16]
        assert key not in weight_map
        weight_map[key] = numbers[17:]
    results = check(weight_map)
    assert results[0] == Counter(orbits=86, distinct=30, excluded_empty=9,
                                 marked=156, excluded_marked=59)
    assert results[1] == Counter(orbits=13, distinct=13, excluded_empty=0,
                                 marked=48, excluded_marked=20)
