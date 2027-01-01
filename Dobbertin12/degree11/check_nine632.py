"""Exact variance comparisons for the two successive hyperplane sections."""
def fails(N, weight, peak):
    # Quadratic sign sums skip the open interval (N/8,N/4).
    t = (N - 2*weight)**2
    a,b = N//8,N//4
    return ((t-a*N)*(b*N-t)+N*(N-a)*(N-b) > peak**2*(N*N-t))

for w in range(592,633,8):
    candidates=[m for m in range(256,w//2+1,8) if not fails(2048,w,2*w-4*m)]
    assert candidates and max(candidates)<=288
    print(w, 'possible minimum >= 256 before second cut', candidates)
    for m in candidates:
        cap=2*w-4*m
        low=(2*m-cap+3)//4
        assert low>64
        assert m!=288 or low>112
        assert fails(1024,m,2*m-4*128)
        if low<=112 and 2*m-4*112>=96:
            assert m in (272,280)
            assert 512-2*(m-112)>max(2*m-4*112,4*36)
print("All such sections excluded")

# Quadratic sections up to labels at 592, including a possible affine slice.
from itertools import product
from check_planes448 import wh
import numpy as np
cases=set()
for i,j,k in product(range(5),repeat=3):
    if abs(i-j)>k or i+j<k:
        continue
    for a,b,c in product((-1,0,1),repeat=3):
        f,g,h=(256+a*(256>>i),256+b*(256>>j),256+c*(256>>k))
        if 0<f<=g<=h and f+g+h==592:
            cases.add((f,g,h,i,j,k))
assert cases=={(128,224,240,1,3,4)}
x=np.arange(2048)
z,u,a,b,c,d,e,f,g,h=[(x>>j)&1 for j in range(10)]
first=z*a*b ^ u*(c*d ^ e*f ^ g*h)
second=((x%8==0)*1) ^ ((x//8%8==0)*1) ^ (e*f*g)
for T in (first,second):
    assert T.sum()==592
    spec=wh(1-2*T)
    assert max(abs(spec[1:]))<2*592
    print("Weight 592, smallest section",(2*592-max(abs(spec[1:])))//4)
