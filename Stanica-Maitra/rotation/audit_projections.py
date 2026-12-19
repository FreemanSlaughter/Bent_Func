"""Independent projection and diagonal-mask audit in fourteen variables.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Run python3 audit_projections.py in the rotation directory, with assertions
enabled. Optional first argument gives another directory containing cases.txt
and remaining.tsv. Uses Python 3.10+ and the standard library only.

This checks the combinatorial reductions and the tables supplied to the
searches. The exclusions at 72 and 96 and for lower-degree diagonals are
inputs to the last step. The large exclusion searches are separate.
"""
from collections import Counter, defaultdict
import csv
from itertools import combinations
from pathlib import Path
import sys

def mask(indices):
    return sum(1 << i for i in indices)

def subsets(n, size):
    return [mask(c) for c in combinations(range(n), size)]

def bits(s):
    return [i for i in range(s.bit_length()) if s & (1 << i)]

def orbit(s, n):
    return {mask((i+j) % n for i in bits(s)) for j in range(n)}

def leaders(n, size):
    return sorted(s for s in subsets(n, size) if s == min(orbit(s, n)))

def labels(sizes):
    return [j for k in sizes for j in leaders(7, k)]

proj_labels = labels((2,3,4))
diag_labels = labels((1,2,3))

def projection(u):
    pairs = mask({i % 7 for i in bits(u)})
    return proj_labels.index(min(orbit(pairs,7)))

def split(z):
    return z & 7, (z >> 3) & 31, z >> 8

def scale(z, a):
    def image(s):
        return min(orbit(mask((a*i) % 7 for i in bits(s)), 7))
    return mask(proj_labels.index(image(proj_labels[i])) for i in bits(z))

def walsh(v):
    w = [1-2*((v >> x)&1) for x in range(128)]
    for i in range(7):
        for x in range(128):
            y = x ^ (1 << i)
            if y > x:
                w[x], w[y] = w[x]+w[y], w[x]-w[y]
    return w

def normalized_diagonals():
    # One linear, three quadratic and five cubic orbits. Omit the constant.
    tables = []
    for j in diag_labels:
        support = orbit(j,7)
        tables.append(mask(x for x in range(128)
                           if sum((x & s) == s for s in support) % 2))
    groups = defaultdict(list)
    counts = Counter()
    for k in range(512):
        f = 0
        for i in bits(k):
            f ^= tables[i]
        w = walsh(f)
        if w[0] == 0:
            groups[k >> 4].append((k,w))
            counts[w[127]] += 1
    return groups, counts

# Direct evaluation of the 73 original quartic orbit sums.
def monomial_tables():
    variables = [mask(x for x in range(16384) if (x >> i) & 1) for i in range(14)]
    data = {}
    for s in leaders(14,4):
        p = 0
        for t in orbit(s,14):
            product = (1 << 16384)-1
            for i in bits(t):
                product &= variables[i]
            p ^= product
        data[s] = p
    return data

def pair_face(s):
    # Integer sign coefficient on the support s repeated in both halves.
    # Even-sized support, so the subset-inversion sign is (-1)^wt(x).
    x = s | (s << 7)
    even = odd = 0
    y = x
    while y:
        if y.bit_count() % 2:
            odd |= 1 << y
        else:
            even |= 1 << y
        y = (y-1) & x
    return even|1, odd

def coefficient(table, face):
    even, odd = face
    return 2*((table & odd).bit_count() - (table & even).bit_count())

def restriction(table):
    # On the opposite-pair slice use t on even positions, 1+t on odd
    # positions, with pair labels i mod 7. The first word is alternating.
    p = 0
    for t in range(128):
        x = mask(i for i in range(14) if ((t >> (i % 7)) ^ i) & 1)
        p |= ((table >> x)&1) << t
    # Normalize by f(0,1), which equals the dual constant by reduction mod 7.
    return p ^ ((1 << 128)-1) if p&1 else p

def reconstruct():
    data = monomial_tables()
    assert len(data) == 73
    piv = [min(j for j in data if projection(j)==i) for i in range(13)]
    free = [j for j in data if j not in piv]
    assert len(free)==60
    # A coordinate multiplier preserves the projection up to pair relabeling.
    for s in data:
        for a in range(1,14,2):
            if a == 7:
                continue
            image = mask((a*i) % 14 for i in bits(s))
            assert 1 << projection(image) == scale(1 << projection(s),a % 7)

    # All 60 kernel generators on the normalized opposite-pair slice.
    offsets = {0}
    for j in free:
        v = restriction(data[j]^data[piv[projection(j)]])
        offsets |= {x^v for x in offsets}
    assert len(offsets)==8
    origins = [0]
    for s in piv:
        origins.extend([v^data[s] for v in origins])
    assert len(origins)==8192

    # Evaluate integer coefficients by subset inversion, not formal
    # enumeration of coverings. The leading residues on these faces depend
    # only on the projection. Under layer exchange all nonfixed collections
    # of the required size cancel in pairs. For sizes 8,10,12,14 the
    # respective sizes of those collections are 2,3,3,4. A repeated
    # projection of two exchanged pairs cannot cover all seven pairs.
    tests = [(pair_face(t),32 if t==127 else 16) for t in labels((5,6,7))]
    dual_faces = [pair_face(127^t) for t in labels((3,))]
    groups, counts = normalized_diagonals()
    admissible = {}
    for z,table in enumerate(origins):
        # f(1)=1 follows from the Walsh sum at 0 modulo 7.
        if not (table >> 16383) & 1:
            continue
        if any(coefficient(table,f) % modulus for f,modulus in tests):
            continue
        c = [coefficient(table,f) for f in dual_faces]
        assert all(x%4==0 for x in c)
        cubic = mask(j for j,x in enumerate(c) if (x//4) % 2)
        # Check the actual sign at the all-ones frequency is attainable
        # on the opposite-pair slice, independently of the dual computation.
        a = restriction(table)
        sums = {128-2*(a^u).bit_count() for u in offsets}
        options = [(k,w) for k,w in groups[cubic] if w[127] in sums]
        assert options and len(options)==len(groups[cubic])
        admissible[z] = options
    assert len(admissible)==320
    print('Quartic orbits, projection rank, free bits',len(data),len(piv),len(free))
    print('Balanced normalized diagonals by signed sum',sorted(counts.items()))
    print('Admissible projections by Q',sorted(Counter(z&7 for z in admissible).items()))

    cases, remaining, patterns = [], [], Counter()
    seen = set()
    for z,options in admissible.items():
        if z in seen:
            continue
        images = {scale(z,a) for a in range(1,7)}
        assert images <= admissible.keys() and not (images & seen) and z==min(images)
        seen |= images
        row = (*split(z),len(images))
        cases.append(row)
        ws = [w[127] for k,w in options]
        # Check every individual mask and every sign under index multiplication.
        for a in range(1,7):
            def permute(t):
                return mask((a*i) % 7 for i in bits(t))
            images_of_masks = dict(admissible[scale(z,a)])
            assert len(images_of_masks)==len(options)
            for k,w in options:
                mapped = mask(diag_labels.index(min(orbit(permute(diag_labels[i]),7)))
                              for i in bits(k))
                assert all(images_of_masks[mapped][permute(t)]==w[t] for t in range(128))
        patterns[tuple(sorted(Counter(ws).items()))] += 1
        # Apply the three separate computer-assisted exclusions.
        accepted = [(k,w) for k,w in options if k>=16 and abs(w[127]) not in (72,96)]
        if not accepted:
            continue
        magnitude, = {abs(w[127]) for k,w in accepted}
        assert magnitude in (16,40)
        for k,w in accepted:
            if magnitude==16:
                assert set(map(abs,w))=={0,16} and w[127]==16
            else:
                assert w[127]==-40 and all((v-8*i.bit_count())%16==0 for i,v in enumerate(w))
                assert all(w[i] in (-24,-8,8,24) for i in subsets(7,3))
        remaining.append((*row,magnitude,tuple(k for k,w in accepted)))
    assert seen == admissible.keys() and len(cases)==72 and len(remaining)==60
    for key,n in sorted(patterns.items()):
        print('Diagonal options (signed sum, count)',key,'representatives',n)
    return piv,free,cases,remaining

def main(path):
    piv,free,cases,remaining = reconstruct()
    lines = (path/'cases.txt').read_text().splitlines()
    assert piv==list(map(int,lines[0].split(':')[-1].split()))
    assert free==list(map(int,lines[1].split(':')[-1].split()))
    assert cases==[tuple(map(int,r.split())) for r in lines if r[:1].isdigit()]
    with (path/'remaining.tsv').open() as source:
        recorded = [(*map(int,row[:5]),tuple(map(int,row[5].split(','))))
                    for row in list(csv.reader(source,delimiter='\t'))[1:]]
    assert remaining==recorded
    for m in (16,40):
        group=[r for r in remaining if r[4]==m]
        print('Magnitude',m,'representatives',len(group),'projections',sum(r[3] for r in group),
              'listed masks',sum(len(r[5]) for r in group))
    print('Exact match for cases.txt and remaining.tsv')

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O so all checks are enabled.')
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('.'))
