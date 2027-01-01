"""Small table for the single-triple restriction in rank four."""
from itertools import combinations, product
from math import isqrt

counts = [[(6,)],[(2,4)],[(0,2,2,2),(1,1,1,3)],
          [(0,0,0,1,1,1,1,2)],[(0,)*10+(1,)*6]]
def profile(g,r):
    # abc plus r cross pairs and g disjoint pairs.
    terms=[7]+[9<<i for i in range(r)]+[3<<(5-2*i) for i in range(g)]
    W=[sum((-1)**((x&j).bit_count()+sum((t&x)==t for t in terms))
           for x in range(128)) for j in range(128)]
    return [64-abs(z)//2 for z in W]

def coset(t,n,m,p,weight):
    # n inactive and t active, each with the same internal linear part.
    q=min(isqrt(256**2*t), {2:256,3:384}.get(t,256*t))
    charge=max(14*p*t,12*p*t+(544-9*weight)*t,12*p*t+9*(64-m)*t-q)
    return 7*n*weight+charge

def run():
    low={}
    for g in range(3):
        for r in range(min(3,4-2*g)+1):
            p=(0,4,6)[g]
            b=profile(g,r)
            m=min(b)
            if (g,r)==(0,1):
                assert sorted(b)==[32]*2+[48]*8+[64]*118
                assert len({i>>3 for i,t in enumerate(b)if t==48})==1
            if (g,r)==(0,2):
                assert sorted(b)==[48]*16+[64]*112
                assert all(b[i:i+8].count(48) in (0,4)for i in range(0,128,8))
            if (g,r) in ((1,0),(1,1)):
                S={i for i,v in enumerate(b)if v==m}
                assert m==40+8*r and len(S)==4<<r
                assert all(x^y^z in S for x,y,z in product(S,repeat=3))
                if not r:assert min(v for v in b if v>m)==56
            for d,patterns in enumerate(counts):
                s=16>>d
                cost=min(sum(min(coset(s-n,n,m,p,v)for v in set(b))
                             for n in ns) for ns in patterns)
                if cost<=2576:low[g,r,d]=cost
    assert low=={(0,0,4):2432,(0,1,4):1664,(0,2,3):2560,
                 (0,2,4):2016,(0,3,2):2560,(0,3,3):2512,
                 (0,3,4):2352,(1,0,4):2240,(1,1,4):2576}
    print('Single-triple preliminary table:',low)

if __name__=='__main__':run()
