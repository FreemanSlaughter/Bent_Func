"""Balanced rank-eight affine-cell bounds. Units of one millionth."""
from math import isqrt
D=10**6
def root(n):return isqrt(n*D*D)+1
lim=3128*D
for i,j in enumerate((46,56,54,60,66)):
    if i:
        b=(1+2**i)*D//2
        for s in range(257):
            q=max(0,16*s*D-128*root(s))
            assert 18*D*(28*j+7*(256-s))+max(9*q,7*(16*s*D-128*b)+2*q)>18*lim
    for s in (0,64,128,256):
        b=2**i
        low=(46 if i==0 else 32 if i==3 else 30) if s==256 else 8 if s==128 else 0
        candidates=[]
        for e in range(low,s+1):
            q=max(0,16*s*D-128*root(s),D*(16*s-128*b-36*e))
            if i==0 and s:
                c=abs(s-2*e)
                q=max(q,16*s*D-128*((D*c+root((s-1)*(s*s-c*c)))//s+1))
            p=q+2*D*(28*j+7*(256-s)+14*e)
            candidates.append(p)
        m=min(candidates)
        if m<=2*lim:
            print(i,s,'margin',round((2*lim-m)/(56*D),4))
            assert (i,s) in {(0,128),(0,64),(0,0),(2,128),(2,64),(3,128),(3,64)}
            assert m+2*D*(28*(64-j))>2*lim
            if s==64:assert m+2*D*6*32>2*lim
            if s==128:assert m+2*D*6*(32 if i==0 else 16)>2*lim
            if s==0:assert m+2*D*6*16>2*lim

from itertools import product
# i,k for M_z, lower j, lower for both quartics
for i,k in product(range(5),repeat=2):
    if i+k<4:continue
    for j,t in [((46,56,58,60 if k==1 else 62,66)[i],46 if i==0 else 32 if i==3 else 30),
                ((60,60,60,68,74)[i],16)]:
        v=128*2**i+128*2**k-8*4**k
        for e in range(t,257):
            a=56*(j+32)+14*e+max(14*t,12*t+max(0,2304-18*e-v))
            assert a>6256

# J paired, w-polar span two, total polar span two, F containing z w_1.
def twist(i,k):
    return {(0,4):46,(1,3):32,(1,4):32,(2,2):30,(2,3):36,
            (2,4):38,(3,3):40,(3,4):42,(4,4):44}[tuple(sorted((i,k)))]
def profile(i):return [128-(128>>i),128,128+(128>>i)]
def triangle(i,j,l):return max(i,j,l)*2<=i+j+l
pairs=[(i,k) for i,k in product(range(1,5),range(5)) if i+k>=4]
for x,y,z in product(pairs,repeat=3):
    i,k=x
    j,t=y
    l,w=z
    if not (triangle(i,j,l) and triangle(k,t,l) and triangle(k,j,w) and triangle(i,t,w)):continue
    m=72 if tuple(sorted((x,y,z))) in [((2,2),(3,1),(3,1)),((2,2),(4,2),(4,2))] else 76
    if min(k,t,w)==0:m=64+twist(*next(p for p in [x,y,z] if p[1]))//2
    if min(i,j,l)==1:m=max(m,80)
    price=min(56*m+192,56*max(m,64+twist(j,t)//2))

    for a,b,c in product(profile(k),profile(j),profile(w)):
        h=(a+b+c)//2
        s,u,r,o=256-h,h-b,h-c,h-a
        if min(s,u,r,o)<0:continue
        p=D*(price+14*h)+max(0,16*u*D-128*root(u))
        p+=sum(max(0,18*d*D-256*root(d)) for d in (r,o))
        v=min(root(s),D*(1+2**k+2**j+2**w)//4)+min(root(s),D*(16+2**i+2**t+2**l)//4)
        p+=max(0,(18*s*D-128*v)*7//9,18*s*D-256*root(s))
        assert p>6256*D
print('Paired J with both w polars independent in a two-dimensional span excluded.')
