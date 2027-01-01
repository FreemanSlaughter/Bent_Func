"""Small independent truth-table checks for transfer, carries and selected bounds."""
from itertools import product

def binary(n):
    return product((0,1),repeat=n)

# X is taken modulo sixteen. At T=1 the active mixed coefficient
# of pi must be D+Y+U+V for every linear lift and either constant lift.
n=0
for A,U,V,Y,c,l,m in binary(7):
    p=0
    for u,v in binary(2):
        F=A^U*u^V*v^u*v
        X=2+4*(A+U*u+V*v-u*v)+8*(c+l*u+m*v+Y*u*v)
        assert (X-2*(-1)**F)%8==0
        p^=((X-2*(-1)**F)//8)&1
    assert p==A^U*V^Y^U^V
    n+=1
print('F mixed transfer, active lifted squares',n)

# Evaluate the three pairs at the triangle of J zeros directly in
# u,v,w coordinates. The fourth vertex of the square is not a J zero.
n=0
for t,H,U,L,A,B,C,c,l,m,nw in binary(11):
    V=t*L
    edges=[]
    for u,y in [(L,U),(1-L,U),(L,1-U)]:
        p=0
        for v in range(2):
            w=y^(t*v)
            Zr=4*(U*L+U*u+V*v+L*w+u*w+t*u*v)
            Zr+=8*(c+l*u+m*v+nw*w+A*u*v+B*u*w+C*v*w+H*u*v*w)
            assert Zr%8==0
            p^=(Zr//8)&1
        edges.append(p)
    a,b,d=edges
    assert a^b==A^t*(B^H^1)^(H^t)*U
    assert a^d==C^H*L
    n+=1
print('J triangle identities, lifted cubes',n)

# Minimize using the full integer ranges and no realizability assumptions.
def bound(m,e,p):
    return 32*(14*e-2*p)+max(0,m-2*p-16)**2

def paired(m,start,inactive=0,split=False):
    return min(bound(m,e,p) for e in range(start,129,2)
               for p in range(max(0,e-128+m),min(m,e-inactive)+1)
               if not split or 2*p==e)

v=[paired(64,8),paired(64,12),paired(72,8,2),paired(72,16,2),paired(64,12,split=True)]
assert v==[4096,5184,5136,7056,6288],v
print('Discrete frequency bounds multiplied by 32',*v)

for radical in (False,True):
    minimum=14 if radical else 12
    weights=range(minimum,129,2)
    def cost(n):
        return 12*max(0,(16+minimum)//2-n)
    def possible(n):
        return radical or n>=16 or n==12
    f=min(12*e+(e if e<16 and not radical else 4)+(0 if radical else cost(e)) for e in weights if possible(e))
    j=min(14*(d-12)+cost(d) for d in weights if possible(d))
    assert f+j==[204,212][radical]
    print('22 22 30, involves z',radical,'F',f,'J',j,'total',f+j,'allowance 200')
