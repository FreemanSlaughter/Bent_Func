"""Small enumeration after the diagonal and extreme-slice exclusions.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from itertools import combinations
from invariant14 import Q,C,D,bits,orbit
from diagonal14 import low_degree_cases

def spectrum(y):
    w=[1-2*v for v in y]
    for j in range(7):
        b=1<<j
        for i in range(128):
            if not i&b:
                w[i],w[i+b]=w[i]+w[i+b],w[i]-w[i+b]
    return list(map(abs,w))

def profile(w):
    return tuple(sorted(Counter(w).items()))

def cubic(q,d):
    edges=[e for i in bits(q) for e in orbit(Q[i],7)]
    selected=[e for i in bits(d) for e in orbit(D[i],7)]
    def h(j):
        k=127^j
        return (int(k in selected)+sum((a|b)==k for a,b in combinations(edges,2)))%2
    return sum(h(j)<<i for i,j in enumerate(C))

def check():
    patterns={}
    options={}
    rows=['Q\tC\tD\torbit_size\tabsolute_sum\tnormalized_diagonal_masks']
    H,A=Counter(),Counter()
    for k in range(512):
        terms=[a for j in bits(k) for a in orbit(([1]+Q+C)[j],7)]
        y=[sum(a&~i==0 for a in terms)%2 for i in range(128)]
        w=spectrum(y)
        if w[0]==0 and k>>4 and w[127] in (16,40):
            H[w[127],profile(w)]+=1
            patterns.setdefault(k>>4,set()).add(w[127])
            options.setdefault(k>>4,[]).append(k)
        if all(y[i]==y[i^127] for i in range(64)) and w[0] in (16,40):
            A[w[0],profile(w)]+=1
    print('Normalized balanced cubics on the dual diagonal')
    for key,count in sorted(H.items()):print(*key,count)
    print('Normalized cyclic functions of degree at most three invariant under complementation')
    for key,count in sorted(A.items()):print(*key,count)
    print('Counts by magnitude at all ones, representative count and projection count')
    count=Counter()
    rejected=set(low_degree_cases())
    with open('cases.txt') as source:
        for r in source:
            if not r[0].isdigit():continue
            q,c,d,s=map(int,r.split())
            key=cubic(q,d)
            assert (key==0)==((q,c,d) in rejected)
            if key:
                mag,=patterns[key]
                rows.append('\t'.join(map(str,[q,c,d,s,mag,','.join(map(str,options[key]))])))
                count[mag,'cases']+=1
                count[mag,'full']+=s
    for m in (16,40):print(m,count[m,'cases'],count[m,'full'])
    assert sum(count.values())==60+288
    assert len(rows)==61
    with open('remaining.tsv','w') as outfile:
        print(*rows,sep='\n',file=outfile)

if __name__=='__main__':check()
