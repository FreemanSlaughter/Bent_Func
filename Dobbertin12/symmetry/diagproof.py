"""Certificate for diagonal F_64^* symmetry in dimension 12. Python >=3.10, no dependencies."""
from itertools import combinations_with_replacement
from math import gcd
P=[1]
for _ in range(62):
    p=2*P[-1]
    P.append(p if p<64 else p^67) # primitive x^6+x+1
assert sorted(P)==list(range(1,64))
T=[1-2*(sum(P[(i<<s)%63]&1 for s in range(6))%2) for i in range(63)]
def L(k,j):
    return 1+sum(T[i]*T[(k*i+j)%63] for i in range(63))
def linbasis(rows):
    piv={}
    for v in rows:
        while v:
            j=v.bit_length()-1
            if j in piv:v^=piv[j]
            else:piv[j]=v;break
    return piv
def vec(v):
    return sum((w&1)<<i for i,w in enumerate(v))
def checkorbit(k):
    d=gcd(k,63)
    # Matrix of orbit Fourier coefficients, rows indexed u=0,1 and v=0 or alpha^h.
    # Columns origin, x!=0,y=0, x!=0,y=t x^k (t!=0), x=0,y in cosets of (F*)^k.
    common=16 if d in (3,9) or d==1 and k not in inverses else 8
    base=[1]+[63]*64+[63//d]*d
    for u in (0,1):
        for v in range(-1,63):
            A=[1,63 if not u else -1]
            A+=[sum((T[i] if u else 1)*(T[(v+j+i*k)%63] if v>=0 else 1)
                     for i in range(63)) for j in range(63)]
            A+=[sum(T[(v+j)%63] if v>=0 else 1 for j in range(a,63,d)) for a in range(d)]
            # Since signs are odd, row differences are divisible by 'common'.
            assert sum(A)%common==0 and all((a-b)%(common//2)==0 for a,b in zip(A,base))
inverses={63-(1<<i) for i in range(6)}
for k in range(1,63):
    if k==min((k<<i)%63 for i in range(6)):checkorbit(k)
print('Orbit matrix congruences verified')
for d in (7,21):
    m=63//d
    assert [sum(T[i::m]) for i in range(m)]==[8-d//7]+[-d//7]*(m-1)
    best=0
    for B in range(-64,65,2):
        for S in range(-80,81):
            c=B-(d//7)*S
            if abs(B+d*S)>72 or c%8:continue
            for r in (0,2):
                ok=[w for w in range(-64,65) if w%4==r and abs(c+8*w)<=72]
                for vals in combinations_with_replacement(ok,m):
                    if sum(vals)==S:
                        best=max(best,sum(a*a for a in vals))
    print('gcd',d,'max',best)
    assert d*best+4<4096
R=[L(62,j)//4 for j in range(63)]
assert all(L(62,j)==4*R[j] for j in range(63))
V=[R[i:]+R[:i] for i in range(63)]
Rm1={vec(row) for row in V}|{0}
X=[vec([x>>i for x in P]) for i in range(6)]
Rm2=[a&b for a in X for b in X]
assert len(Rm1)==64 and len(linbasis(X+list(Rm1)))==6
# At each filtration step, reduce current generators mod2, divide the
# kernel generators by 2, and include pivot rows again for doubled lifts.
for level in range(3):
    basis={}
    kernel=[]
    for row in V:
        while (w:=vec(row)):
            j=w.bit_length()-1
            if j in basis:row=[a-b for a,b in zip(row,basis[j])]
            else:basis[j]=row;break
        else:kernel.append([a//2 for a in row])
    W=[vec(row) for row in basis.values()]
    print('level',level,'rank',len(W))
    if level<2:assert set(W)<=Rm1
    else:assert len(linbasis(W+Rm2))==21
    V=kernel+list(basis.values())
idx={x:i for i,x in enumerate(P)}
A=[x for x in P if R[idx[x]]%2]
assert len(A)==32 and all(x^1 in A for x in A)
x0=A[0];span=[0]
for x in A:
    if x^x0 not in span:span+=[s^x^x0 for s in span]
assert len(span)==32
hist={}
for d in range(-1,63):
    z=[R[i]+(2*R[(i+d)%63] if d>=0 else 0) for i in range(63)]
    n=sum(y%4==2 for y in z)
    hist[n]=hist.get(n,0)+1
    assert n>=12
    def f(x):return int(z[idx[x]]%8 in (3,5))
    v=[f(x0^x)^f(x0^x^1) for x in span]
    for i in range(5):
        for j in range(32):
            if j>>i&1:v[j]^=v[j^(1<<i)]
    assert max(i.bit_count() for i in range(32) if v[i])==2
print('2 mod 4 cases',hist,'and derivative degrees verified')
