"""Projection weight zero. Small-case check in the same row coordinates."""
from orbit import mul,units,action
from parity import check
from itertools import combinations,product
from functools import reduce
from operator import xor

def dot(x,y):return (x&y).bit_count()%2
def B(x,y,z):return mul(mul(x>>3,y&7)^mul(x&7,y>>3),z)&1
def translated(A,t):return frozenset(x^t for x in A)
def canonical(A):return min(tuple(sorted(translated(A,t))) for t in A)

def octads(z):
    # Identify H with its dual by B_z. An octad containing the origin
    # must have seven remaining vectors of mutual pairing one.
    sites=[sum(B(v,i,z)<<j for j,i in enumerate(units)) for v in range(64)]
    assert len(set(sites))==64
    def tuples(selection,pool):
        if len(selection)==7:
            A=[0]+[sites[v] for v in selection]
            assert reduce(xor,A)==0
            for i,j in combinations(range(6),2):
                assert sum((x>>i)&(x>>j)&1 for x in A)%2==B(1<<i,1<<j,z)
            yield canonical(A)
        else:
            for h,v in enumerate(pool):
                yield from tuples(selection+[v],[w for w in pool[h+1:] if dot(sites[v],w)])
    reps=list(tuples([],list(range(1,64))))
    assert len(reps)==288 and len(set(reps))==36
    return sorted(set(reps))

def basis_maps():
    for a,b,c,d in product(range(8),repeat=4):
        if mul(a,d)^mul(b,c)==1:
            yield action(lambda x,y: (mul(a,x)^mul(b,y))+8*(mul(c,x)^mul(d,y)))

def all_cuts(reps):
    return [translated(b,t) for b in reps for t in range(64)]

def zero():
    # Scaling suffices to make directions 1,a,a^2 all have cut size 8.
    U,V,W=map(octads,[1,2,4])
    A=frozenset(U[0])
    orbit=set()
    for g in basis_maps():
        orbit.add(canonical([g[x] for x in A]))
    assert orbit==set(U)
    C=all_cuts(W)
    count=0
    for b in all_cuts(V):
        if len(A&b)<2:continue
        ab=A|b
        for c in C:
            if len(ab|c)<=15:
                assert len(ab|c)==15
                assert check([],sorted(ab|c),[A,b,c])
                count+=1
    assert count==84
    print('w=0: 36 first-cut translation classes in one orbit,',count,'triples, all force parity zero.')
if __name__=='__main__':zero()
