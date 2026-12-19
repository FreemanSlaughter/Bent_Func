"""Integer verifier for both four-bit block cases. Python 3.10+."""
from itertools import combinations, product
from collections import defaultdict
from pathlib import Path
import json

X = range(16)
def Q(i):
    return int(((i & 3)==3) != ((i & 12)==12))

def dot(i,j):
    return (i & j).bit_count() % 2

O = [i for i in X if not Q(i)]
N = [i for i in X if Q(i)]
H = [[1-2*dot(i,j) for i in X] for j in X]
K = [[sum(H[b][i^j] for b in O) for i in X] for j in X]

def transform(s):
    return [sum(x*y for x,y in zip(s,r)) for r in H]

def even():
    for k in range(1,7):
        maximum = -10**6
        count = 0
        for more in combinations(range(1,16), k-1):
            sites = (0,)+more
            rest = [i for i in X if i not in sites]
            for signs in product((-1,1), repeat=k-1):
                h = [0]*16
                for i,v in zip(sites,(1,)+signs):
                    h[i] = v
                v = [sum(row[i]*h[i] for i in sites) for row in K]
                E = sum(h[i]*v[i] for i in sites)
                best = 96*sum(abs(v[i]) for i in rest)-224*E
                negatives = signs.count(-1) + sum(v[i]>0 for i in rest)
                if negatives%2:
                    best -= 192*min(abs(v[i]) for i in rest)
                assert best<=256*k
                maximum=max(best,maximum)
                if best<256*k: continue
                assert k in (1,4)
                count += 1
                assert all(v[i] for i in rest)
                s = h.copy()
                for i in rest: s[i]=1 if v[i]<0 else -1
                options = [None]
                if negatives%2:
                    low=min(abs(v[i]) for i in rest)
                    options=[i for i in rest if abs(v[i])==low]
                for flip in options:
                    if flip is not None: s[flip] *= -1
                    Z=transform([x+4*y for x,y in zip(s,h)])
                    B=transform(h)
                    if k==1:
                        assert sum(Z[b]**2 for b in O)==96
                        assert sum(int(Z[b]%8!=0) for b in O)==6
                        assert any(Z[b]%8 for b in N)
                    else:
                        assert all(x%8==0 for x in Z)
                        assert sorted((abs(Z[b]),abs(B[b])) for b in N)==[(0,0)]*3+[(24,4)]*3
                    if flip is not None: s[flip] *= -1
        print("k",k,"maximum",maximum,"normalized h at equality",count)

def check_orbits():
    # Construct all invertible affine permutations preserving Q.
    pairs=set()
    triples=set()
    for a in O:
        for b,c in product(O,repeat=2):
            if len({a,b,c})<3 or not Q(a^b^c): continue
            for d in O:
                if d in (a,b,c) or Q(a^b^d) or Q(a^c^d):continue
                for e in O:
                    if e in (a,b,c,d) or Q(a^b^e) or Q(a^c^e) or not Q(a^d^e):continue
                    f=[a]
                    for j in (b,c,d,e): f=f+[x^j^a for x in f]
                    assert len(set(f))==16 and all(Q(i)==Q(f[i]) for i in X)
                    pairs.add((f[0],f[1]))
                    for j in (2,4):triples.add((f[0],f[1],f[j]))
    assert len(pairs)==90 and len(triples)==720

def generate(m):
    good=[b for i,b in enumerate(O) if not m>>i&1]
    parts=defaultdict(list)
    for v in product((-5,-1,1,5),repeat=8):
        key=tuple(sum(x*y for x,y in zip(H[b],v)) for b in good)
        parts[key].append(v)
    for key in parts:
        target=tuple((2-x)*H[b][8] for b,x in zip(good,key))
        for left,right in product(parts[key],parts.get(target,())):
            z=left+right
            Z=transform(z)
            if any(x%8!=2 for x in Z): continue
            h=[x//5 if abs(x)==5 else 0 for x in z]
            B=transform(h)
            P=[3*x-16*y for x,y in zip(Z,B)]
            U=transform([abs(y) for y in h])
            yield Z,B,P,U

def check_case(blocks,m,case,d,certs):
    e={j:1 for j in O}
    for j,code in zip([b for i,b in enumerate(O) if m>>i&1],case):
        e[j]=1+2*int(code)
    r={j:(1 if e[j]==1 else (0 if e[j]==3 else d)) for j in O}
    minima=[10**12]*len(certs)
    valid=0
    for Z,B,P,U in blocks:
        if any(abs(Z[j]//2-r[j])>e[j]-r[j]**2 for j in O):continue
        valid+=1
        a={'k':64*U[0]-32,'tq':64*sum(U[j] for j in N)-88,
           'p2q':64*sum(P[j]**2 for j in N)-98304,
           'h1':sum(16-64*B[j] for j in O if e[j]==1)}
        for w in (3,5,7):
            I=[j for j in O if e[j]==w]
            a['z2_'+str(w)]=sum(64*Z[j]**2-256*w for j in I)
            a['-z2_'+str(w)]=-a['z2_'+str(w)]
            a['z_'+str(w)]=sum(64*Z[j]-128*r[j] for j in I)
            a['p2_'+str(w)]=sum(64*P[j]**2-16384 for j in I)
            a['h_'+str(w)]=sum(64*B[j]-24*r[j]-8 for j in I)
        for j in range(1,16):a['t'+str(j)]=64*U[j]-16
        for i,c in enumerate(certs):
            minima[i]=min(minima[i],sum(a[t]*x for t,x in c.items()))
    assert valid
    margins=[]
    for ell in X:
        gap=max(v+sum(c.get('t'+str(j),0)*4*(Q(j)^dot(j,ell)) for j in range(1,16))
                for c,v in zip(certs,minima))
        assert gap>0,(m,case,d,ell,gap)
        margins.append(gap)
    print("O mask",m,"profile",case,"central value",d,"blocks",valid,"gap",min(margins))

def odd():
    cert=json.loads(Path(__file__).with_name('dual.json').read_text())
    assert all(type(u)==int and u>=0 for group in cert.values() for c in group for u in c.values())
    for m in (7,11):
        blocks=list(generate(m))
        cases=['000','100','200','300','210','110','111'] if m==7 else ['111']
        for case in cases:
            for d in range(-2,3) if max(case)>='2' else [0]:
                check_case(blocks,m,case,d,cert.pop(f'{m} {case} {d}'))
    assert not cert

if __name__=='__main__':
    if not __debug__:raise SystemExit("Enable assertions")
    check_orbits()
    odd()
    even()
    print("All rank-four cases excluded.")
