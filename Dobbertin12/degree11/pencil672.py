"""Weight 672 cubics with a zero nine-flat and minimum 192 or 224."""
from itertools import combinations
from functools import cache
from collections import defaultdict
from check_pencil656lo import rows, rank, span, sections, q9
from check_high640 import anf, Search, sig
from check_planes448 import wh
import numpy as np

def mat(M,v):
    x=0
    for i,r in enumerate(M):
        if v>>i&1:x^=r
    return x

def alt(s,t):
    a=[0]*s
    for k,(i,j) in enumerate(combinations(range(s),2)):
        if t>>k&1:a[i]|=1<<j;a[j]|=1<<i
    return a

def pairs(n,s):
    assert n<=s and n%2==0
    return [1<<(i^1) if i<n else 0 for i in range(s)]

@cache
def orbits(s,r):
    # Act on alternating forms by transvections preserving A and radical maps.
    A=pairs(r,s)
    I=[1<<i for i in range(s)]
    maps=[[(i^h if a>>j&1 else i) for j,i in enumerate(I)]
          for h in range(1,1<<r) for a in (mat(A,h),)]
    maps += [[(k^(1<<j) if t==i else k) for t,k in enumerate(I)] for i in range(s) for j in range(r,s) if i!=j]
    for m in maps:
        assert rank(m)==s
        assert all((mat(A,m[i])&m[j]).bit_count()%2==A[i]>>j&1 for i in range(s) for j in range(s))
    n=s*(s-1)//2
    lookup=[]
    for m in maps:
        lut=[0]*(1<<n)
        for a in range(n):
            B=alt(s,1<<a)
            lut[1<<a]=sum(((mat(B,m[i])&m[j]).bit_count()%2)<<k for k,(i,j) in enumerate(combinations(range(s),2)))
        for i in range(1,len(lut)):lut[i]=lut[i&(i-1)]^lut[i&-i]
        lookup.append(lut)
    seen=set();out=[]
    for a in range(1<<n):
        if a in seen:continue
        out.append(a);todo=[a];seen.add(a)
        for b in todo:
            for p in lookup:
                j=p[b]
                if j not in seen:seen.add(j);todo.append(j)
    return out

def extend(a,r,shift):
    # Complete an alternating form to a symplectic one and invert.
    s=len(a)
    rad=[i for i in range(1<<s) if not mat(a,i)]
    k=len(rad).bit_length()-1
    if s+k>r:return None
    a=a[:]+[0]*k
    for j in range(k):
        i=(rad[1]&-rad[1]).bit_length()-1
        rad=[v for v in rad if not v>>i&1]
        a[i]|=1<<(s+j);a[s+j]|=1<<i
    a += [u<<(s+k) for u in pairs(r-s-k,r-s-k)]
    assert rank(a)==r
    inv={mat(a,x):x for x in range(1<<r)}
    I=list(range(s))+list(range(shift,shift+r-s))
    return [(1<<I[i])|(1<<I[j]) for i,j in combinations(range(r),2) if inv[1<<i]>>j&1]

def polars(p,q):
    for s in range(max(0,p+q-9),min(p,q)+1):
        for r in range(0,s+1,2):
            P=extend(pairs(r,s),p,s)
            if not P:continue
            for t in orbits(s,r):
                Q=extend(alt(s,t),q,p)
                if Q:yield P,Q,(s,r,t)

def candidates():
    w=np.arange(512)
    for p,q,r in ((4,4,288),(4,6,256),(4,8,240),(6,6,224)):
        for P,Q,key in polars(p,q):
            s,a,t=key
            d=p+q-s
            R=set(P)^set(Q)
            if r!=256 and rank(rows(R))!={288:6,240:8,224:6}[r]:continue
            x,y=q9(P),q9(Q)
            if x.sum()>256:x^=1
            if y.sum()>256:y^=1
            I=span(rows(R))
            for j in range(min(512,(1<<d)+1)):
                if j>min(j^l for l in I):continue
                z=x^y^(np.bitwise_count(j&w).astype(int)%2)
                if z.sum()==512-r:z^=1
                if z.sum()!=r:continue
                f=np.array([np.zeros(512,int),x,y,z]).T.ravel()
                assert f.sum()==672
                yield (p,q,s,a,t,j),f
                if r!=256:break

def classes():
    """Descent to the period quotient and affine equivalence by signed Walsh search."""
    sigs=defaultdict(list)
    reps={}
    count=0
    for key,f in candidates():
        count+=1
        mn=int(min(sections(f)))
        if mn==128:continue
        assert mn in (192,224)
        d=max(anf(f)).bit_length()
        t=f[:1<<d]
        assert rank(list(map(int,np.flatnonzero(wh(1-2*t)))))==d
        K=(mn,d,sig(t))
        for i,ch in sigs[K]:
            if ch.solve(t):break
        else:
            i=len(reps)
            sigs[K].append((i,Search(t)))
            reps[i]=(d,anf(f))
            print('P%02d'%i,mn,d,*reps[i][1])
            assert mn==(192 if i<29 else 224)
    print('candidate records',count,'distinct classes',len(reps))
    return reps

MODELS = {
    0: (9, [3, 13, 49, 70, 386]),
    1: (8, [3, 14, 21, 41, 194]),
    2: (11, [3, 11, 13, 49, 70, 386, 1538]),
    3: (10, [3, 19, 21, 41, 70, 138, 770]),
    4: (11, [3, 21, 41, 70, 138, 770, 1027]),
    5: (11, [3, 14, 21, 41, 194, 770, 1027]),
    6: (11, [3, 13, 49, 70, 138, 770, 1027]),
    7: (10, [3, 7, 13, 14, 49, 194, 770]),
    8: (11, [3, 13, 14, 49, 194, 770, 1027]),
    9: (9, [3, 13, 35, 49, 70, 138, 274]),
    10: (10, [3, 13, 49, 70, 138, 274, 515]),
    11: (9, [3, 7, 13, 14, 49, 82, 386]),
    12: (9, [3, 13, 14, 35, 49, 82, 386]),
    13: (10, [3, 13, 14, 49, 82, 386, 515]),
    14: (9, [3, 7, 13, 22, 49, 74, 386]),
    15: (10, [3, 13, 22, 49, 74, 386, 515]),
    16: (8, [3, 7, 13, 14, 49, 82, 162]),
    17: (9, [3, 13, 14, 49, 82, 162, 259]),
    18: (9, [3, 13, 22, 49, 74, 162, 259]),
    19: (8, [3, 7, 13, 26, 38, 49, 194]),
    20: (9, [3, 13, 26, 38, 49, 194, 259]),
    21: (9, [3, 13, 26, 38, 49, 50, 194, 259]),
    22: (8, [3, 7, 13, 14, 49, 50, 194]),
    23: (9, [3, 13, 14, 49, 50, 194, 259]),
    24: (11, [13, 49, 70, 138, 274, 1538]),
    25: (11, [13, 22, 49, 74, 386, 1538]),
    26: (10, [13, 49, 70, 138, 274, 546]),
    27: (10, [13, 22, 49, 74, 162, 770]),
    28: (10, [13, 26, 38, 49, 50, 194, 770]),
    29: (11, [37, 73, 145, 262, 522, 1042]),
    30: (11, [13, 14, 49, 193, 274, 1538]),
    31: (10, [13, 22, 81, 161, 266, 546]),
    32: (10, [13, 14, 50, 81, 161, 770]),
    33: (9, [13, 26, 38, 49, 50, 193, 322]),
    34: (9, [13, 26, 49, 70, 193, 290]),
    35: (8, [13, 49, 50, 74, 98, 134, 146, 193, 194]),
}

if __name__=="__main__":
    print('id / minimum / core dimension / ANF masks')
    got=classes()
    assert got==MODELS
