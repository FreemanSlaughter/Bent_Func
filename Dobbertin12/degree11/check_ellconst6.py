"""Exact rational bounds for constant internal matrices of rank zero."""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import isqrt

# Multipliers for the two cost bounds and three moment equalities
certificates={
(2,1): ('175/1352', '315/1352', '167/1352', '-11/5408', '853/1352') ,
(2,2): ('10243/49680', '7/16', '5627/49680', '-43/24840', '15773/24840') ,
(3,1): ('0', '0', '0', '0', '29/40') ,
(3,2): ('73/672', '7/32', '73/672', '-19/6720', '19/56') ,
(3,3): ('449/4256', '7/32', '449/4256', '-137/42560', '373/2660') ,
(4,1): ('0', '0', '0', '0', '1/6') ,
(4,2): ('0', '0', '0', '0', '1/6') ,
(4,3): ('17/320', '7/64', '43/960', '-1/384', '-1/24') ,
(4,4): ('5/102', '7/64', '5/102', '-271/130560', '1/1632') ,
(5,1): ('0', '0', '0', '0', '3/16') ,
(5,3): ('1/48', '5/192', '1/192', '-1/768', '-1/24') ,
(5,4): ('17/640', '7/128', '43/1920', '-1/768', '-1/24') ,
(5,5): ('77/3200', '7/128', '77/3200', '-7/6400', '-53/3800') ,
}

def span(rows):
    ans=[0]
    for r in rows:
        ans.extend([x^r for x in ans])
    return ans

def scalar_data():
    e=[sum(1<<x for x in range(64) if x>>i&1) for i in range(6)]
    full=(1<<64)-1
    T=e[0]^e[1]^(e[0]&e[1])^(e[2]&e[3])^(e[4]&e[5])
    assert T.bit_count()==36
    aff=span(e+[full])
    ans=set()
    pairs=set()
    for q in span([u&v for u,v in combinations(e,2)]):
        counts={((p&(full^T)).bit_count(), (p&T).bit_count())
                for a in aff for p in [q^a]}
        l=min(x+y for x,y in counts)
        d=min(36+x-y for x,y in counts)
        pairs.update((l,d,x,y) for x,y in counts if x+y)
        ans.update((l,x,y) for x,y in counts if x+y)
    assert all(x or y==36 for l,x,y in ans)
    rows=[p for p in pairs if p[0]>=24 and p[2]>0]
    total=0
    for combo in combinations_with_replacement(rows,3):
        X=sum(v[2] for v in combo)//2
        Y=sum(v[3] for v in combo)//2
        if X+36-Y>11 or Y>36 or max(v[2] for v in combo)>X or max(v[3] for v in combo)>Y:
            continue
        total+=1
        assert sum(v[1]==16 for v in combo)>=2
        assert any(v[:2]!=(24,16) for v in combo)
    assert total==12
    print("Surviving rank pairs for the divided-square argument",total)
    return sorted(ans)

def beta(n):
    k=isqrt(n)
    if (k^n)&1:
        k-=1
    return k+Q(n-k*k,2*k+2)

def price(n):
    return max(0,Q(18*n-32*beta(n),16))

def bound(h,r,rows):
    N=1<<h
    Z=1<<(h-r)
    j=18-Q(16,1<<r) if r>=2 else 11
    if r==1 and h-r>=2:
        j=Q(95,7)
    if r==2 and h-r>=2:
        j=16
    f=[0,6,9,11,12,13][h-r]
    cap=Q(361,8)-Q(7,4)*(j+f)
    if cap<0:
        return Q(7,4)*(j+f)
    a,b,u,v,w=map(Q,certificates[h,r])
    assert 0<=a*N<=Q(7,4) and 0<=b*N<=Q(7,4)
    val=(Q(7,4)-a*N)*j+(Q(7,4)-b*N)*f+18*N*u-1296*v+36*w
    def scalar(l,x,y):
        return a*l+b*x-u*y-v*(36-2*y)**2
    val+=(Z-1)*min(scalar(l,x,y) for l,x,y in rows if not l)
    m=min(scalar(l,x,y) for l,x,y in rows if l and x)
    val+=(N-Z)*m+min(0,scalar(28,0,36)-m)
    val+=min(n-u*N*n/2+v*N*n*n-w*n for n in range(37) if n<=cap)
    val+=(N-1)*min(price(n)+v*N*n*n-w*n for n in range(37) if price(n)<=cap)
    return val

if __name__=='__main__':
    rows=scalar_data()
    print("Scalar triples",len(rows))
    for h in range(2,6):
        out=[bound(h,r,rows) for r in range(1,h+1)]
        print("Dimension",h,"bounds",', '.join(map(str,out)))
        assert min(out)>Q(361,8)
