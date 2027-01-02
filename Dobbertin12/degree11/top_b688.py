"""Moment restrictions independent of the lower terms of b24 and b25."""
from collections import Counter
from itertools import combinations
from pathlib import Path

import numpy as np

MON=[[x for x in range(2048) if x.bit_count()==i] for i in range(8)]
MODELS=Path(__file__).with_name('boundary688_models.txt').read_text().splitlines()
SPECIAL=44015363887272

def bits(n):
    while n:
        k=n&-n
        yield k.bit_length()-1
        n^=k

def pack(indices):
    return sum(1<<i for i in indices)

def kernel(rows):
    """Masks for a basis of all linear dependencies of the given binary rows."""
    piv={}
    out=[]
    for i,m in enumerate(rows):
        u=1<<i
        while m and m.bit_length() in piv:
            x,y=piv[m.bit_length()]
            m^=x
            u^=y
        if m:piv[m.bit_length()]=m,u
        else:out.append(u)
    return out

def inconsistent(rows):
    """In each row bit zero is the constant term."""
    piv={}
    for m in rows:
        m=int(m)
        while m and m.bit_length() in piv:m^=piv[m.bit_length()]
        if m==1:return True
        if m:piv[m.bit_length()]=m
    return False

def terms(j):
    d,*a=map(int,MODELS[j].split())
    assert d==11
    return [m for m in a if m.bit_count()==3]

def gram_floor(j):
    # Unknown quadratic terms of T. Compute all moments through order three
    # as linear expressions in these 55 coefficients plus a constant term.
    A=terms(j)
    base=Counter(x|y|z for x,y,z in combinations(A,3))
    other=[Counter(x|y|k for x,y in combinations(A,2))for k in MON[2]]
    def moment(V,t):return sum(a for q,a in V.items() if q|t==2047)%2
    def coeff(t):
        return moment(base,t)|pack(1+i for i,V in enumerate(other)if moment(V,t))
    affine=[0]+MON[1]
    cols=affine+MON[2]
    val={x|y:coeff(x|y) for x in cols for y in affine}
    M=np.array([[val[x|y]for x in cols]for y in affine],dtype=np.int64)
    assert M[:,:12].max()==1 and M[0].max()==1
    # Radical of affine pairings. Keep only homogeneous linear forms.
    U=np.arange(4096)
    R=(U[:,None]>>np.arange(12)&1)
    L=R@M[:,:12]&1
    rad=np.flatnonzero((L==0).all(axis=1)&(U%2==0))
    r={24:6,25:4}[j]
    assert len(rad)==2**(11-r)
    basis=[int(x)for x in rad if x.bit_count()==1]
    assert len(basis)==11-r
    # Pass to the quotient modulo the row corresponding to the constant.
    k=next(x for x in range(len(cols)) if M[0,x]==1)
    M=M^(M[:,k,None]*M[0])
    C=np.zeros((4096,len(cols)),dtype=np.int64)
    for i in range(12):C^=R[:,i,None]*M[i]
    # At b24 rule out every hyperplane in rad. At b25 rule out rad itself.
    for y in rad[1:] if j==24 else [0]:
        J=[x for x in rad if (int(x)&int(y)).bit_count()%2==0]
        assert inconsistent(C[J].ravel())
    h=r+1+(2 if j==24 else 1)
    return 2*h-r

def rule_out_equality():
    # The only b24 mask at defect 318. Compute G(3,3), then try extending
    # its moment data to degree seven under equality in the dimension bound.
    _,*a=map(int,MODELS[24].split())
    m=[x for x in a if x.bit_count()>=2]+[MON[2][k]for k in bits(SPECIAL)]
    H=Counter(x|y for x,y in combinations(m,2))
    M=[0]*2048
    for t in MON[5]+MON[6]:
        M[t]=sum(z for x,z in H.items() if x|t==2047)%2
    for i,t in enumerate(MON[7]):M[t]=1<<(i+1)
    A=MON[1]+MON[2]+MON[3]
    G=[pack(i for i,x in enumerate(A)if M[x|y])for y in A]
    K3=kernel(G)
    K2=kernel(G[:66])
    assert (len(A)-len(K3),66-len(K2))==(174,48)
    def pairings(k):
        # Pair a polynomial with all degree-four monomials.
        Z=[A[i]for i in bits(k)]
        S=[]
        for x in MON[4]:
            v=0
            for y in Z:v^=M[x|y]
            S.append(v)
        return S
    piv={}
    for k in K2:
        S=pairings(k)
        assert max(S)<=1
        u=pack(i for i,w in enumerate(S)if w)
        while u and u.bit_length() in piv:u^=piv[u.bit_length()]
        if u:piv[u.bit_length()]=u
    assert len(piv)==18 and 174+2*(len(piv)+1)==212
    def equations():
        for k in K3:
            p=pairings(k)
            for i in sorted(piv,reverse=True):
                v=p[i-1]
                if v:
                    for y in bits(piv[i]):p[y]^=v
            yield from p
    assert inconsistent(equations())

if __name__=='__main__':
    assert __debug__
    assert gram_floor(24)==12 and gram_floor(25)==8
    rule_out_equality()
    print('Gram floors 12 and 8. Equality at 212 excluded for',SPECIAL)
