"""Integer checks for the exceptional eight-flat and its five marked sites."""
from itertools import product, combinations
from collections import Counter

def dot(i,j):
    return (i&j).bit_count()%2

def counts():
    rows=Counter()
    for signs in product((1,-1),repeat=8):
        row=[sum(s*(-1)**dot(i,j) for i,s in enumerate(signs))//2 for j in range(8)]
        rows[tuple(sorted(map(abs,row)))]+=1
        for x in row:
            assert 4*(x%3!=0)==x*x+3*(x%2)-12*(abs(x)>=3)
    return sorted(rows.items())

def profiles():
    for r in (3,4):
        T=[0,1,2,4,3 if r==3 else 8]
        for cs in product((0,1),repeat=r*(r-1)//2):
            def q(z):
                return sum(w*((z>>i)&(z>>j)&1) for w,(i,j) in
                           zip(cs,combinations(range(r),2)))%2
            pos=Counter()
            for a in range(1<<r):
                v=sum((-1)**(q(t)+dot(a,t)) for t in T)
                mass=sum((-1)**(q(t)+dot(a,t)) for t in range(1<<r))*16//(1<<r)
                pos[-v]+=((256>>r)+mass)//2
                pos[v]+=((256>>r)-mass)//2
            assert sum(pos.values())==256 and sum(v*n for v,n in pos.items())==-80
            assert sum(v*v*n for v,n in pos.items())==1280
            yield tuple(pos[i] for i in range(-5,6,2))

if __name__=='__main__':
    if not __debug__: raise SystemExit("Assertions required")
    print(counts())
    result=sorted(set(profiles()))
    assert len(result)==10
    for row in result: print(*row)
