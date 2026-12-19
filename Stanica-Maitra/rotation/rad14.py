"""Generate affine subspaces of potential quartics with singular dual sextic.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Use Python 3.10+ with assertions enabled, alongside dual14.py.
"""
import dual14 as d
from dual14 import basis, signatures, table, equations, subsets, orbit, bits
from dual14 import evaluate, solver, xor, span, combinations, Counter, expanded
from functools import cache
import sys

d.Qreps,d.Oreps=[sorted(x for x in subsets(7,k) if x==min(orbit(x))) for k in (2,4)]
C=sorted(x for x in subsets(7,3) if x==min(orbit(x)))
B=basis()
B.sort(key=lambda col: signatures(col[1]) or (256-col[0]))
assert [signatures(a) for _,a,_ in B] == [1<<i for i in range(8)]+[0]*65
T=[table(a) for _,a,b in B]
M=equations([b for _,a,b in B])

def wedge(alpha):
    # For a 9-set, sum the coefficients of gamma_2 obtained by removing
    # one z index in alpha. Use each rotated alpha for every 9-set orbit.
    A=[None]*7
    for j in range(3,7):
        reps=[s for s in subsets(14,8) if s==min(orbit(s)) and (s>>7).bit_count()==j]
        vac=[s for s in subsets(14,9) if s==min(orbit(s)) and (s>>7).bit_count()==j]
        ref={r:i for i,x in enumerate(reps) for r in orbit(x)}
        lut=[0]*len(reps)
        for i,s in enumerate(vac):
            for k,z in enumerate(sorted(orbit(alpha))):
                for b in bits(s&z):
                    lut[ref[s^(1<<b)]]^=1<<(7*i+k)
        A[j]=[[xor(lut[i] for i in bits(t)) for t in col] for col in M[j]]
    return A

def proj(a):
    return xor(1<<C.index((m>>7)|(m&127)) for m in bits(a)
               if m>>7 < m&127 and ((m>>7)|(m&127)) in C)

P=[proj(a) for _,a,_ in B]
assert not any(P[38:])

@cache
def admissible(q,c,t):
    # Parities of covering six, five, and seven opposite pairs.
    A=[v for j in bits(q) for v in orbit(d.Qreps[j])]
    B2=[v for j in bits(c) for v in orbit(C[j])] + [v for j in bits(t) for v in orbit(d.Oreps[j])]
    h=Counter(i|j|k for i,j,k in combinations(A,3))
    h.update(i|j for i in A for j in B2)
    if any(v%2 for k,v in h.items() if k.bit_count()>=5):
        return False
    b=sum(i|j|k|l==127 for i,j,k,l in combinations(A,4))
    b+=sum(i|j|k==127 for i,j in combinations(A,2) for k in B2)
    b+=sum(i|j==127 for i,j in combinations(B2,2))
    return b%2==0

def quadspan(A,labels,c):
    # Values of the vector-valued quadratic A on c+span(labels).
    # Polarization gives the increment when adding each generator.
    values=[evaluate(A,c)]
    singles=[evaluate(A,x) for x in labels]
    for i,x in enumerate(labels):
        change=[values[0]^evaluate(A,c^x)]
        for j in range(i):
            derivative=singles[i]^singles[j]^evaluate(A,x^labels[j])
            change.extend([v^derivative for v in change])
        values.extend([v^w for v,w in zip(change,values)])
    return values

def linear_solve(A,labels):
    # Polarizing A at each label gives linear functions of the offset c.
    # Store the columns to avoid evaluating a quadratic for each derivative.
    cols=[[xor(A[min(i,k)][max(i,k)] for i in bits(x) if i!=k)
           for k in range(73)] for x in labels]
    const=[evaluate(A,x) for x in labels]
    assert not any(xor(col[i] for i in bits(y)) for col in cols for y in labels)
    def solve(c):
        piv,ker={},[]
        for label,col,b in zip(labels,cols,const):
            v=b^xor(col[i] for i in bits(c))
            while v:
                k=v.bit_length()
                if k not in piv:
                    piv[k]=v,label
                    break
                w,h=piv[k]
                v^=w
                label^=h
            else:
                ker.append(label)
        v=evaluate(A,c)
        while v:
            if v.bit_length() not in piv:
                return None
            w,h=piv[v.bit_length()]
            v^=w
            c^=h
        return [c]+ker
    return solve

def check(A,alpha,q,t):
    m=(q<<5)|t
    if evaluate(A[6],m):
        return
    s5,k5=solver(A[5],m,8,38)
    w=s5(evaluate(A[5],m))
    if w is None:
        return
    c=m^w
    s4,k4=solver(A[4],m,38,68)
    solve=linear_solve(A[3], k4+[1<<i for i in range(68,73)])
    counts=Counter()
    for x,y in zip(span(k5),quadspan(A[4],k5,c)):
        z=s4(y)
        if z is None:
            continue
        u=z^c^x
        if not admissible(q,xor(P[i] for i in bits(u)),t):
            continue
        affine=solve(u)
        if affine is not None:
            k=len(affine)-1
            counts[k]+=1
            print(alpha,q,t,k,*(' '.join([str(v&((1<<64)-1)),str(v>>64)]) for v in affine))
    if counts:
        print(alpha,q,t,dict(counts),file=sys.stderr,flush=True)

if __name__=='__main__':
    # Write truth tables for the basis on the 1161 orbits of length 14
    # and then on the other 21 orbits. The alternating orbit comes first
    # among the short orbits.
    R=[x for x in range(16384) if x==min(expanded(x))]
    R.sort(key=lambda x:(len(expanded(x))!=14,x!=127,x))
    assert (len(R),R[1161])==(1182,127)
    for r in R:
        print(len(expanded(r)),*sorted(expanded(r)))
    for p in T:
        z=sum(((p>>r)&1)<<i for i,r in enumerate(R))
        print(*[(z>>(64*i))&((1<<64)-1) for i in range(19)])
    for alpha in (23,127):
        A=wedge(alpha)
        for q in (1,7):
            for t in range(32):
                if any(admissible(q,c,t) for c in range(32)):
                    check(A,alpha,q,t)
