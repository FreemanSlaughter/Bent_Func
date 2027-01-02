"""Weight 688 cubics with a zero nine-flat and no constant hyperplane."""
from collections import defaultdict
from check_pencil656lo import rows, rank, span, sections, q9
from check_high640 import anf, Search, sig
from check_planes448 import wh
import numpy as np

from pencil672 import polars

def candidates():
    w=np.arange(512)
    for p,q,r in ((4,6,272),(4,8,256),(6,6,240)):
        for P,Q,key in polars(p,q):
            s,a,t=key
            d=p+q-s
            R=set(P)^set(Q)
            if r!=256 and rank(rows(R))!=8:continue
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
                assert f.sum()==688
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
            assert mn==(192 if i<16 else 224)
            print('P%02d'%i,mn,d,*reps[i][1])

    print('candidate records',count,'distinct classes',len(reps))
    return reps


MODELS = {
    0: (11, [3, 13, 49, 70, 386, 1538]),
    1: (10, [3, 14, 21, 41, 194, 770]),
    2: (10, [3, 13, 49, 70, 138, 770]),
    3: (11, [3, 13, 35, 49, 70, 138, 274, 1538]),
    4: (11, [3, 7, 13, 14, 49, 82, 386, 1538]),
    5: (11, [3, 13, 14, 35, 49, 82, 386, 1538]),
    6: (11, [3, 7, 13, 22, 49, 74, 386, 1538]),
    7: (11, [3, 13, 49, 70, 138, 274, 546, 1027]),
    8: (10, [3, 7, 13, 14, 49, 82, 162, 770]),
    9: (11, [3, 13, 14, 49, 82, 162, 770, 1027]),
    10: (11, [3, 13, 22, 49, 74, 162, 770, 1027]),
    11: (10, [3, 7, 13, 26, 38, 49, 194, 770]),
    12: (11, [3, 13, 26, 38, 49, 194, 770, 1027]),
    13: (11, [3, 13, 26, 38, 49, 50, 194, 770, 1027]),
    14: (10, [3, 7, 13, 14, 49, 50, 194, 770]),
    15: (11, [3, 13, 14, 49, 50, 194, 770, 1027]),
    16: (11, [14, 37, 73, 145, 274, 1538]),
    17: (11, [13, 22, 49, 193, 266, 1538]),
    18: (10, [13, 26, 38, 81, 161, 770]),
    19: (10, [13, 50, 81, 161, 262, 522]),
    20: (10, [13, 26, 38, 49, 50, 193, 770]),
}
A30 = (10,[2,13,50,194,770])

if __name__=="__main__":
    assert classes() == MODELS
    x=np.arange(2048)
    f=np.bitwise_xor.reduce([(x&a)==a for a in A30[1]]).astype(int)
    assert f.sum()==688 and min(sections(f))==128
    assert rank(list(map(int,np.flatnonzero(wh(1-2*f)))))==A30[0]
    print("A30",128,A30[0],*A30[1])
