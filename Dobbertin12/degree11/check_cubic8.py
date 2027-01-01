from fractions import Fraction as Q
from itertools import product


def active(m):
    costs = {(0,0,0)}
    for v in range(8):
        sign = -1 if (v==0) ^ bool(m*(v&1)) else 1
        costs = {(a+sign*h,d+324-h*h,b^int(h in (10,-6))) for a,d,b in costs
                 for h in (18,10,2,-6,-14)}
    return tuple(min(Q(d,8)+Q(a*a,256) for a,d,b in costs if b==p) for p in range(2))


def scalar(t):
    cases = set()
    for i in range(5):
        for k in range(4-i,5):
            for s,v in product((-1,0,1),repeat=2):
                if i+k==4 and s*v and s*v!=(128-t)//8:
                    continue
                w = 128-s*(128>>i)
                u = (w+t-128+v*(128>>k))//2
                n = w-u
                if 0<=n<=256-t and 0<=u<=t and w:
                    cases.add((i,k,n,u))
    return sorted(cases)


def bound(t):
    return 4*((Q(68*t,256)+15-Q(1,8))*Q(16,7)-32) - Q(256-t,2)-Q(617*t,448)


if __name__=='__main__':
    rows = [active(m) for m in range(2)]
    print('Nonbalanced cell bounds', rows)
    assert rows==[(Q(617,16),Q(993,16)),(Q(81,16),Q(497,16))]
    vals=scalar(120)
    assert all(n%4==0 and (n>=28 or (i,k,u)==(4,0,120)) for i,k,n,u in vals)
    assert {u for i,k,n,u in vals if n==28}=={36,84}
    costs=[j-d-Q(11*u,56)+Q(235,28) for j,d,u in [
        (138,0,120),(110,14,120),(142,42,120),(158,56,120),
        (158,120-44,120),(158,102-42,102),(166,120-42,120),
        (166+10,120-28,120),(184+30,120,120)]]
    print('Weight 960, upper bound and smallest lower bound',bound(120),min(costs))
    assert min(costs)>bound(120)
