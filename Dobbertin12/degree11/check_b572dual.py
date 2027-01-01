"""Two-mask checks at 572. Read the output of check_b572switch.cpp on stdin."""
from itertools import product
from functools import cache
from collections import Counter
import sys
import numpy as np
from check_b572 import B, L, q0, y, p, A, Q, P, wt
from check_planes448 import wh

L = L.ravel()
B = B.ravel()
r = 1-2*q0.ravel()
x = np.arange(1024)
e = x >> 8
cells = 8*e+4*p(x&3)+p((x&255)>>2)

# For m=256,768 use scale 2. The last three masks have scale 8.
masks = [
    [0,8,4,-4,8,4,-4,-8,0,-8,-4,4,-8,-4,4,8,-16,0,4,4,0,0,-4,-4,-12,0,0,-4,8,4,-4,-8],
    [4,2,4,1,11,4,-4,-5,-4,-2,-4,-1,-11,-4,4,5,-2,-1,4,4,3,0,-4,-1,4,-4,-3,-2,9,4,-4,-7],
    [-32,-16,16,-16,11,16,-16,5,32,16,-16,16,-11,-16,16,-5,8,-16,-8,-16,5,0,-16,-5,-8,-16,8,-16,-5,16,-16,-11],
    [-32,0,16,0,48,16,-16,0,32,0,-16,0,-48,-16,16,0,0,0,16,0,0,0,0,16,-16,-16,0,16,16,16,-16,-32],
    [-16,-8,16,-8,32,16,-16,0,16,8,-16,8,-32,-16,16,0,-16,-16,-16,-16,48,16,-16,-48,-16,-16,16,16,16,16,-16,-16],
]

@cache
def odd(j,kind=-1,bit=0):
    f=np.array(masks[j])[cells]
    scale=2 if j<2 else 8
    costs=np.full(1024,10**8)
    H=kind*(e>=2)*P[x%256] ^ (bit*L)
    for a,b in product(range(-17,18,2),repeat=2):
        ok=((a-r-4*B)%8==0)&((b-r-4*(B^L))%8==0)
        if kind>=0:
            ok &= (a-b-4*L-8*H)%16==0
        costs[ok]=np.minimum(costs[ok],scale*(510-a*a-b*b)-(a+b)*f[ok])
    assert costs.max()<10**8
    return costs.sum(),abs(wh(f))

def test(T,M,F,C,kind=-1):
    # Modulate X and Z by the same character. F used on T=1,M=0 only.
    g=4*T*(1-M)*(1-2*F)*r*(1-2*T)
    cost=224*C+112*sum(M*(1-T))+144*sum(T*(1-M))-136*sum(T)+2048+256
    ghat=abs(wh(g))
    if kind<0:
        return max(2*cost+a-np.maximum(2*ghat,f).sum() for a,f in map(odd,[0,1]))
    return min(max(8*cost+a-np.maximum(8*ghat,f).sum()
                   for a,f in (odd(j,kind,bit)for j in [2,3,4]))for bit in [0,1])

def labels():
    Qy=Q[x%256]; Py=P[x%256]; Ay=A[x%256]
    a=test(Qy^(e!=3),L,Ay^((e>=2)*Py),64)
    b=test(Qy^(e!=2),1-L,Ay^Py,40)
    c=test(Qy^(e!=2),1-L,Ay,68)
    assert min(a,b,c)>0
    print('Doubled excesses for label tests',a,b,c)

def switching():
    counts=Counter()
    low=10**9
    for row in sys.stdin:
        z,h,m,C,n,v,eps,room,*mm=map(int,row.split())
        assert h in (0,1) and len(mm)==4
        counts[h]+=1
        R=Q[x%256]^(m>>e&1)
        M=(eps>>e&1)^(wt(x&v)%2)
        T=R^M
        assert n==T.sum()
        K=A[x%256]^(((e>=2)&(1-h))*P[x%256])
        k=0
        for i in range(8):
            for j in range(i):
                if z>>k&1:K^=x>>i&x>>j&1
                k+=1
        K^=(wt(np.array(mm)[e]&x&255)%2)^(np.array(mm)[e]>>8)
        assert C==sum(K*(1-R))
        # Slope of the unknown affine word multiplying L is zero.
        assert (mm[0]^mm[1]^mm[2]^mm[3])&255==0
        excess=test(T,M,K^L,C,h)
        assert excess>0
        low=min(low,excess)
    assert counts=={0:4360,1:48}
    print('Switching survivors checked',sum(counts.values()),'least scaled excess',low)

if __name__=='__main__':
    labels()
    switching()
