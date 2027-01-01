"""Small multiplication and circuit comparisons in elliptic862*.md."""
from collections import Counter
from itertools import combinations
from check_elliptic66 import square, dimension, signature, rank
import numpy as np


def bounds():
    A={3,12,48,192}
    B={3,12,48}
    a,b=square(A),square(B)
    for masks, bound in [({5},144),({65,3},160),({65,5},144),({65},112)]:
        Q=B^masks
        assert dimension(Q)==6
        actual=signature(a^square(Q))
        assert actual[2]==bound
        print('S masks',sorted(masks),'bound',actual[2])
    for V in [15,23,7+64,21+64,3+192,5+192]:
        x=signature(b^{V})[2]
        y=signature(a^b^{V})[2]
        j=(V&63).bit_count()
        if j==4: assert y>=144
        if j==3: assert y>=120
        if j==2: assert x>=152
        print('Volume mask',V,'bounds',x,y)
    assert signature(a^b^{15})[2]>=152
    assert signature(a^{15,3+16+64})[2]>=168


def two_factors():
    # Projected extra fourth part is 12 times an arbitrary alternating
    # form on the other six coordinates.  The factor plane is either
    # isotropic or nonsingular for the inverse polar.
    pairs=[i for i in range(0,256,4) if i.bit_count()==2]
    assert len(pairs)==15
    for A in ({5,10,48,192},{3,12,48,192}):
        G=square(A)
        counts=Counter()
        for k in range(1<<15):
            R={x for i,x in enumerate(pairs) if k>>i&1}
            value=signature(G^{3|x for x in R})[2]
            counts[value]+=1
            if value<152:
                assert value==128 and 3 in A and R==A-{3}
        if 3 in A:
            assert counts[128]==1 and counts[152]==651
        else:
            assert min(counts)==160
        print('Factor plane', 'nonsingular' if 3 in A else 'isotropic', sorted(counts.items()))


def anf(f):
    a=f.copy()
    for i in range(6):
        v=a.reshape(-1,2,1<<i)
        v[:,1]^=v[:,0]
    return a


def pairing(x,y):
    return ((x&y).bit_count()+x.bit_count()*y.bit_count())%2


def orbit(F):
    x=np.arange(64)
    ops=[x^np.array([t*pairing(i,t) for i in range(64)]) for t in range(1,64)]
    ops+=[x^(1<<j) for j in range(6)]
    seen={F.tobytes()}
    words=[F]
    for g in words:
        for op in ops:
            u=g[op]
            key=u.tobytes()
            if key not in seen:
                words.append(u)
                seen.add(key)
    assert len(words)==2304
    return words


def cells():
    F=np.array([int(i.bit_count() in (0,5,6)) for i in range(64)])
    assert {i for i,b in enumerate(anf(F)) if b and i.bit_count()>=4}=={
            i for i in range(64) if i.bit_count()==4}
    L=np.array([[(i&j).bit_count()%2 for i in range(64)] for j in range(64)])
    labels=np.array([L[i]+2*L[j] for i,j in combinations(range(1,64),2)
                     if i<(i^j)<j])
    assert labels.shape==(651,64)
    def free(g):
        return (labels[:,None,g!=0]==np.arange(4)[None,:,None]).sum(axis=2)==0
    positions=free(F)
    count=0
    for g in orbit(F):
        R={i for i,b in enumerate(anf(F^g)) if b and i.bit_count()>=3}
        assert all(i.bit_count()==3 for i in R)
        rows=[sum(1<<(u^(1<<i)) for u in R if u>>i&1) for i in range(6)]
        if rank(rows)!=3:
            continue
        count+=1
        factors=[]
        for l in range(1,64):
            terms=set()
            for i in range(6):
                b=1<<i
                if l&b:
                    terms^={u|b for u in R if not u&b}
            if not terms:
                factors.append(l)
        assert len(factors)==7 and any(pairing(x,y) for x,y in combinations(factors,2))
        allowed=free(g).any(axis=1)
        for i in np.where(F==0)[0]:
            assert (allowed & positions[np.arange(651),labels[:,i]]).any()
    assert count==70
    print('Six-bit circuits',2304,'with volume differences',count)


if __name__=='__main__':
    bounds()
    two_factors()
    cells()


def projection():
    from itertools import product
    for a,cap in ((169,8),(192,6)):
        tested=0
        for i,j,k,m in product(range(17),range(9),range(6),range(5)):
            d=i+2*j+3*k+4*m
            if d>2*cap or d%2 or not d:
                continue
            tested+=1
            odd=i+k
            if odd and odd<8:
                continue
            if not odd and (j==2 or j%2):
                continue
            v=2*(i+4*j+9*k+16*m-16)
            if 4*v<256+5*d-a-2*cap:
                continue
            e=i+j+k+m-1
            if odd==8:
                e=3+j+m
            if not odd and j:
                e-=1
            assert v>2**e, (a,i,j,k,m,d,v,e)
        print('Projection comparison',a,cap,'tuples',tested)


if __name__=='__main__':
    projection()
