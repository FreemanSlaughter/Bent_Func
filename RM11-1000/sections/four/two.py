"""Integer verifier for residue two at m=36. Python 3.10+."""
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

def values(Z,B,V,U,p,r,ell):
    t=sum(p)
    g={'m':64*U[0]-36,'un':64*sum(U[j] for j in N)-112}
    for j in X:
        if j:
            g['u'+str(j)] = 64*U[j]-20+4*(Q(j)^dot(j,ell))
        g['v'+str(j)] = 64*V[j]**2 - 63*256
        if j in O:
            e=1+2*p[O.index(j)]
            g['e'+str(j)] = 64*Z[j]**2-256*e
            g['-e'+str(j)] = -g['e'+str(j)]
            g['z'+str(j)] = 64*Z[j]-128*r[j]
            g['b'+str(j)] = 64*B[j]-24*r[j]-8
            g['-b'+str(j)] = -64*B[j]+24*r[j]-8
        else:
            g['e'+str(j)] = 64*Z[j]**2-4096-512*(6-t)
            g['-e'+str(j)] = 4096-64*Z[j]**2
    return g

def check():
    check_orbits()
    cert=json.loads(Path(__file__).with_name('dual36.json').read_text())
    assert all(type(u)==int and u>=0 for group in cert.values() for c in group.values() for u in c.values())
    for m in (7,11):
        blocks=list(generate(m))
        cases=['0000','1000','2000','1100','3000','2100','1110'] if m==7 else ['1101']
        for case in cases:
            p=list(map(int,case+'000000'))
            for a in ((-1,0,1) if p[0]>=2 else (1-p[0],)):
                r={j:1-p[i] for i,j in enumerate(O)}
                r[0]=a
                data=cert.pop(''.join(map(str,p))+' '+str(a))
                valid=0
                margins=[]
                for Z,B,V,U in blocks:
                    if any(abs(Z[j]//2-r[j])>1+2*p[i]-r[j]**2 for i,j in enumerate(O)): continue
                    valid+=1
                    for ell in X:
                        g=values(Z,B,V,U,p,r,ell)
                        c=data['None'] if 'None' in data else data[str(ell)]
                        score=sum(v*g[key] for key,v in c.items())
                        assert score>0
                        margins.append(score)
                print("Profile",case,"center",a,"blocks",valid,"gap",min(margins))

    assert not cert
if __name__=='__main__':
    if not __debug__:raise RuntimeError("Assertions must be enabled.")
    check()
