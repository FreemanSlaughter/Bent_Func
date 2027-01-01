"""Weight 1088, rank eight, F with constant paired matrix."""
from check_const960 import profiles
from itertools import product
def floor(i,k):return [46,56,58,60 if k==1 else 62,70 if k==0 else 66][i]
def twist(i,k):
    return {(0,4):46,(1,3):32,(1,4):32,(2,2):30,(2,3):36,
            (2,4):38,(3,3):40,(3,4):42,(4,4):44}[tuple(sorted((i,k)))]
def m(i):return 128-(128>>i)
S=profiles(136)
left=set()
for i,k,u,v in S+[(0,4,0,0)]:
    basic=7*(120+u)+5*(136-v)
    if not i:
        if not u:continue
        if u==120:
            assert 56*28+basic+120>3264
            continue
        for j,b in [(46,0),(56,32),(58,48),(60,56)]:
            assert j*28+basic+6*(128-j-b)>3264
        assert 46*28+basic+28+6*(min(v,136-v)+4)>3264
        continue
    d=min(y for a,b,x,y in S if a==i and b==k)
    if k:
        assert 72*28+basic+6*d>3264
        assert (60,60,60,68,74)[i]*28+basic+6*d>3264
    j=floor(i,k)
    for y,z,t in product(range(5),repeat=3):
        if y+z<4 or not abs(i-y)<=t<=i+y or not abs(k-z)<=t<=k+z:continue
        extra=max(0,m(y)+m(t)-2*j)
        count=max(20,d,2*twist(y,z)-u)
        assert 28*j+basic+6*(count+110-j)>3264
        count=max(count,min(v,136-v))
        if 28*j+basic+6*(count+extra)<=3264:
            left.add((i,k,u,v))
            if k==0:
                assert (i,u,v)==(4,0,136)
                assert y==0 or t==0
            else:
                assert y==0 or t==0
                assert (i,k,u,v) in [(3,1,28,100),(3,1,36,108),(4,1,32,104)]
                assert j*28+basic+6*min(v,136-v+(48 if i==3 else 24))>3264
print('Special paired cases', sorted(left))
from math import isqrt
residual=set()
for i,k,u,v in S:
    p=10*28 if u<=20 else 14*u
    extra=28*2+6*8 if i==0 and u<120 else 0
    if (i,k,u,v)==(1,4,24,40):extra=28*3
    if k==1 and i>=3 and 136-v+u==64:extra=28*3
    f=(p+14*(136-v))*10**6+max(0,18*v*10**6-128*(1+isqrt(v*10**12)))
    assert f+10**6*28*(72 if k else 79)>3264*10**6
    if f+10**6*(28*floor(i,k)+extra)<=3264*10**6:
        residual.add((i,k,u,v))
print('One-dimensional M residual',sorted(residual))
