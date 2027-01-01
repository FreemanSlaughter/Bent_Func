"""Uniform rank-six phase checks. Run the C++ checker as well."""
from itertools import permutations, combinations, product
from functools import cache
from collections import Counter
from check_r10pairs import sq,rank

X,Y=3,12
P={17,36,10}
U=[P,P|{X},P|{Y},P|{X,Y}]
four=[sq(u) for u in U]
G=[{63^x for x in g} for g in four]


def r2(g):
    return rank([sum(1<<(i^(1<<j)) for i in g if i>>j&1) for j in range(6)])


def strength(g):
    return (r2(g)+2)*8 if g else 0


def wing(g,n):
    # Wedge the fourth form with a covector by contracting its dual.
    def nonzero(mask):
        return any(sum(1 for i in g if (i>>j&1) and (i^(1<<j))&mask)%2
                   for j in range(6))
    t=sum(nonzero(x<<n) for x in (1,2,3))
    return max(16*bool(t),8*t)


cons=[(1,2,0,1,1),(3,4,0,1,5),(1,3,0,2,2),(2,4,0,2,6),(1,4,1,2,7),(2,3,1,2,3)]
Ycost=[0,64,96,112]
Zcost=[0,32,64,80]


@cache
def templates(missing):
    rows=[]
    for x in product(range(4),repeat=5):
        if sum(x[1:])<3 and missing!=4: continue
        for y0,y1 in product(range(4),repeat=2):
            z=(x[0],y0,y1)
            if all(x[i]+x[j]+z[k]+z[l]>=3 for i,j,k,l,t in cons if t!=missing):
                cost=tuple(Ycost[i] for i in x)+(Zcost[y0],Zcost[y1])
                if sum(cost)<=340:
                    rows.append(cost)
    return rows


def ok(dis,m,bb,missing):
    lo=(m,)+dis+bb
    for floor in templates(missing):
        costs=[max(x,y) for x,y in zip(lo,floor)]
        if missing==4:
            # t in the plane p,s. The sum map is nonzero, so some C weight >=64.
            costs[1:5]=sorted(costs[1:5])
            costs[4]=max(64,costs[4])
        if sum(costs)<=340: return True
    return False


def inside():
    assert [r2(u) for u in U]==[6]*4
    for i,j in combinations(range(4),2):
        assert r2(G[i]^G[j])==(4 if i^j==3 else 2)
    pairs=list(combinations(range(6),2))
    results=Counter()
    for k in range(1<<15):
        D={1<<l|1<<r for i,(l,r) in enumerate(pairs) if k>>i&1}
        d=tuple(strength(g^D) for g in G)
        m=strength(D)
        b=(wing(D,0),wing(D,2))
        if ok(d,m,b,0):
            # A weight for a rank-six divided square that varies in a
            # radical direction must be at least 88.
            assert not D or D in G
            # For D=0, all four d words have these leading forms.
            # For D in G the m word does. The other weights keep their floors.
            for floor in templates(0):
                lo=(m,)+d+b
                costs=[max(x,y) for x,y in zip(lo,floor)]
                for i in (range(1,5) if not D else [0]):
                    if floor[i]>0:costs[i]=max(costs[i],88)
                assert sum(costs)>340
            results[m]+=1
    assert results=={0:1,64:4}
    print('No outside coordinate, possible fourth parts before rigidity',sum(results.values()),'after 0')


def one():
    tally=0
    for miss in range(1,8):
        for m,bb,d in [(32,(0,16),(64,)*4),(48,(0,24),(56,)*4),(48,(16,16),(56,)*4),
                        (56,(16,24),(48,)*4),(64,(24,24),(32,32,48,48))]:
            for ds in set(permutations(d)):
                if ds[0]==ds[3]==32 or ds[1]==ds[2]==32: continue
                for b in set(permutations(bb)):
                    assert not ok(ds,m,b,miss)
                    tally+=1
    print('One outside coordinate, lower bound and relation lists',tally,'remaining 0')


if __name__=='__main__':
    inside()
    one()
