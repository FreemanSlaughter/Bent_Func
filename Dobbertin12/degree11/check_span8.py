"""Verify signed tests on the m=2 leaves printed by -DDETAIL_M2."""
from collections import Counter
from functools import lru_cache
from itertools import product
import sys
from check_cubic1024 import active, inactive, sign

def unpack(r):
    ik, u, n = map(int,r.split('.'))
    return ik//10, ik%10, u, n

# A price consists of scale, pd, d0, U^2, full tests (i,d,c0,c1)
# and restricted tests (i,b,c0,c1). All coefficients are scaled.
prices = [
(16,112,336,0,[(0,0,10,6)],[]),
(976,11776,14832,80,[(0,0,90,486)],[(0,3,-316,316)]),
(1600,25170,17086,75,[(0,0,318,318)],[(0,2,-516,516)]),
(128,0,3152,4,[(0,0,54,54)],[(0,3,-84,84),(2,2,0,-6)]),
(128,0,0,4,[(0,0,54,54)],[(0,3,-84,84)]),
(160,0,0,0,[(0,0,12,9),(0,1,-68,-68),(1,0,14,-14),(1,1,34,34),(2,0,14,-14),(2,1,34,34),(3,0,14,-66),(3,1,34,47)],[(1,1,49,-49),(2,2,49,-49)]),
(160,0,0,0,[(0,0,11,11),(0,1,-69,-52)]+[(i,0,16,-16) for i in (1,2,3)]+[(i,1,36,36) for i in (1,2,3)],[(1,2,-38,-38),(2,1,-38,-38),(3,3,-38,-38)]),
]

@lru_cache(None)
def cell(k,q,m,Q):
    scale,pd,d0,U,F,R = prices[k]
    assert scale%16==0 and min(pd,d0,U)>=0
    scale,pd,d0,U=4*scale,4*pd,4*d0,4*U
    best = 10**12
    for d,p,z in product(range(2),repeat=3):
        nu = int(m!=0)
        if not q and p!=Q^nu:continue
        if q and z!=p^1^nu^Q^d:continue
        g = sign(p^1^nu^Q if q else z^nu^d)
        f,w = [0]*4,[0]*4
        for i,a,*c in F:
            f[i] += c[q]*sign(d*a)
            w[i] += c[1-q]*sign(d*a)
        for i,b,*c in R:
            f[i] += c[q]*sign((m&b).bit_count())
        A,B = {},{}
        for v,j,h in active(m+4*q):
            if j==p:
                x = g*v[0]
                cost = scale*h-4*g*sum(a*b for a,b in zip(v,f))
                A[x] = min(A.get(x,10**12),cost)
        for v,h in inactive(m+4*(1-q),z if q else z^nu):
            y = v[0]
            cost = scale*h-4*sum(a*b for a,b in zip(v,w))
            B[y] = min(B.get(y,10**12),cost)
        val = min(a+b+scale//16*(x-y)**2 + U*(x+y)**2//4
                  for x,a in A.items() for y,b in B.items() if (x+y)%4==3)
        best = min(best,val-(pd*p if q else (pd+d0)*z))
    return best

def proof(row):
    t = int(row[0])
    M = [(0,4,0,0)]+list(map(unpack,row[1:4]))
    j,n,u,nd,d = map(int,row[4:9])
    W = list(map(unpack,row[9:13]))
    excess = int(row[13])
    assert M[1][0]>=1 and M[3][0]>=2
    J = max(j,174 if M[3][0]>=3 else 170)
    if excess+44800*(J-j)>0:return 0
    groups = {}
    for q,m in product(range(2),range(4)):
        total = t if q else 256-t
        nz = n if q else u
        cnt = total-nz if not m else nz-M[[0,2,1,3][m]][q+2]
        ones = sum(sign((i&m).bit_count())*(W[i][q+2]-M[i][q+2]) for i in range(4))
        assert ones%4==0 and 0<=ones//4<=cnt
        groups[q,m,1],groups[q,m,0]=ones//4,cnt-ones//4
    def lower(k,h):
        scale,P,D,U,F,R=prices[k]
        value=sum(c*cell(k,*G) for G,c in groups.items() if c)
        value+=4*(P*nd+D*d-U*64*256)
        for i,a,x,y in F:value-=4*max(abs(x),abs(y))*256*(1<<(h*a))
        for i,b,x,y in R:
            r,s=M[b][:2]
            value-=4*max(abs(x),abs(y))*128*((1<<r)+(1<<s))
        return value,4*28*scale
    for h in (1,4):
        req=J
        if all(i==k==2 for i,k,_,_ in M[1:]):
            req=max(req,178 if h==4 else 174)
        if [i*10+k for i,k,_,_ in M[1:]]==[13,22,31] and h==4:req=max(req,182)
        for k in range(len(prices)):
            a,b=lower(k,h)
            if a>b*(320-req):
                print(" ".join(row[:4]), row[9], "h<2" if h==1 else "h>=2",
                      "J*>=",req,"E>=",a,"/",b,"price",k+1)
                break
        else:
            raise ValueError((row,h))
    return 1

if __name__=="__main__":
    rows=[line.split() for line in sys.stdin]
    assert len({tuple(r[:4]) for r in rows})==33
    counts=Counter(proof(r) for r in rows)
    assert counts=={0:35,1:6}
    print("Verified 33 profiles, 41 leaves, none remain.")
