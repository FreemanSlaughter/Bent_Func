"""Verify the four labels and the small-cost alternatives at weight 572."""
from itertools import combinations, product
from collections import Counter
import numpy as np
from check_r10pairs import rank
from check_planes448 import wh

def wt(x):return np.bitwise_count(x).astype(int)
def p(x):return (wt(x)+1)//2

y=np.arange(256)
l=p(y&3)+p(y>>2)
Q=(l+1)%2
A=np.isin(l,[0,1,4]).astype(int)
P=((y&3)==0).astype(int)
e=np.arange(4)[:,None]
X=(2*(y&3)+8*(wt(y&3)%2)+16*(y>>2))^((e%2)*1022)^((e>>1)*1009)
q0=(p(X)-1)%2
B=1^((wt(X)&3)==3)^(wt(X)>>2&1)
L=(X&1)&(1^(X>>1)^(X>>2)^(X>>3))
E=(wt(X[2])<=2).astype(int)
T=np.vstack([np.ones(256,int), y>>np.arange(8)[:,None]&1])

def gram(u):
    return rank((((T*u)@T.T%2)@(1<<np.arange(9))).tolist())

def check():
    assert len(set(X.flat))==1024 and Q.sum()==120 and (abs(wh(1-2*Q))==16).all()
    assert (L==(e==2)).all() and (q0==(Q^(e==1))).all()
    assert (B==(A^((e>>1)*P)^L*q0)).all()
    assert B.sum(1).tolist()==[46,46,74,66]
    r=1-2*q0
    g=2*p(X)-5
    assert np.all((g-r-4*B)%8==0)
    for z in (0,1):
        t=r*(g-4*z*L)
        assert np.all((t[(B^z*L)==0]==1)|(t[(B^z*L)==0]==-7))
        assert ((t==-7)==(z*L*(wt(X)<=2))).all()
    assert E.sum()==7 and gram(E)==7
    groups=Counter()
    peak=count=0
    forms=wt(np.arange(256)[:,None]&y)%2
    for i,j in combinations(range(1,256),2):
        if (i^j)<j:continue
        for a,b in product((0,1), repeat=2):
            h=(forms[i]^a)*(forms[j]^b)
            peak=max(peak,int(h@A))
            count+=1
            cost=int(h@(1-B[3]))
            if cost<=37:
                groups[cost,gram(E^(h*B[2]))]+=1
                if cost==22:assert np.array_equal(h,P)
    assert count==43180 and peak==22
    assert groups=={(22,1):1,(32,7):21,(34,5):21,(36,3):84}
    print('Six-flats',count,'maximum on A',peak,'weight and rank',sorted(groups.items()))

if __name__=='__main__':check()
