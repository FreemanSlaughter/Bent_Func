"""Check the two-layer inequalities and rank certificates with exact arithmetic."""
from itertools import product
from pathlib import Path
from collections import Counter

SEED = int('68B7EF2DA03B0D3EA00DB6A96DD99AEAFDB9C842B6D5DC8C4526CE0DD29020DB'
           'B75FE3314568344E73688FF0CB2482E065231869E1AA4583765CC491F8A8DB12',16)
N = 512
X = range(N)
F = [(-1)**((SEED >> i)&1) for i in X]
A = [[sign*(-1)**((u&i).bit_count()) for i,sign in enumerate(F)] for u in X]
s = list(map(sum,A))
assert max(map(abs,s)) == 28

def solutions(rows,cols,sign,expected_rank,p=1009):
    """All ternary solutions after weakening the equations modulo the prime p."""
    matrix = [[A[u][x] % p for x in cols]+[sign[u] % p] for u in rows]
    pivots = []
    for j in range(len(cols)):
        k = len(pivots)
        i = next((i for i in range(k,len(rows)) if matrix[i][j]),None)
        if i is None:
            continue
        matrix[i],matrix[k] = matrix[k],matrix[i]
        a = pow(matrix[k][j],-1,p)
        matrix[k] = [(a*b)%p for b in matrix[k]]
        for i,row in enumerate(matrix):
            if i!=k and row[j]:
                matrix[i] = [(b-row[j]*c)%p for b,c in zip(row,matrix[k])]
        pivots.append(j)
    assert all(not any(row) for row in matrix[len(pivots):])
    free = [i for i in range(len(cols)) if i not in pivots]
    assert len(pivots)==expected_rank
    print(len(rows),'rows,',len(cols),'columns, rank',len(pivots),'modulo',p)
    for guess in product((0,1,2),repeat=len(free)):
        m = dict(zip(free,guess))
        for j,row in zip(pivots,matrix):
            m[j] = (row[-1]-sum(row[i]*m[i] for i in free)) % p
        if all(x<=2 for x in m.values()):
            yield tuple(cols[i] for i in sorted(m) for _ in range(m[i]))

def certificate(name):
    z=list(map(int, Path(__file__).with_name(name+'.txt').read_text().split()))
    assert len(z)==N
    v=[sum(x*y for x,y in zip(w,z)) for w in zip(*A)]
    return z, v, max(v)

def test_dual():
    z,v,U=certificate('dual52')
    T=sum(map(abs,z))
    assert (U,T)==(100000004,500000002)
    assert sum(a*b for a,b in zip(z,s))==28*T
    assert all(b==0 or abs(b)>36 for b in z)
    assert max(abs(y) for i,y in enumerate(v) if i!=146)==184257538
    assert max(abs(sum(abs(a)*b for a,b in zip(z,w))) for w in list(zip(*A))[1:])==184257538
    assert v[146]*F[146]==T
    assert 2*T>9*U and 3*T-184257538>12*U and 2*T-184257538>7*U
    print('Dual for peak 54. U, T, maximum outside exceptional direction', U,T,184257538)
    z2,v2,U2=certificate('odd146')
    D=sum((t-row[146]*F[146])*b-26*abs(b) for row,t,b in zip(A,s,z2))
    assert (U2,D)==(10000005,80000005) and 7*U2<D
    print('Odd pair, exceptional direction. U, D',U2,D)
    C=[i for i,x in enumerate(v) if U-x<=10*U-2*T]
    I=[i for i,x in enumerate(z) if x]
    assert (len(I),len(C))==(114,89)
    L=list(solutions(I,C,[2*((x>0)-(x<0)) for x in z],84))
    peaks=Counter(max(abs(t-sum(row[x] for x in l)) for row,t in zip(A,s)) for l in L)
    print('Even pair with ten changes. Peak counts',sorted(peaks.items()))
    assert peaks=={30:21,38:6}

def cert_low(k,n):
    z,v,U=certificate('d'+str(k))
    D=sum(a*y-k*abs(y) for a,y in zip(s,z))
    assert D>(n-1)*U and D<=n*U
    slack=n*U-D
    C=[i for i,x in enumerate(v) if U-x<=slack]
    I=[i for i,x in enumerate(z) if abs(x)>slack//(2 if n==15 else 4)]
    print('Peak cap, U, D, slack, mandatory rows, admissible columns',k,U,D,slack,len(I),len(C))
    return z,I,C

def test_low():
    z,I,C=cert_low(25,15)
    assert len(I)==len(C)==111
    rhs=[t-25*((y>0)-(y<0)) for t,y in zip(s,z)]
    L=list(solutions(I,C,rhs,111))
    assert len(L)==1
    rows=[t-sum(row[x] for x in L[0]) for row,t in zip(A,s)]
    assert max(map(abs,rows))==25
    print('Only candidate with 15 changes',L[0])
    J=[i for i,r in enumerate(rows) if abs(r)>=23]
    assert len(J)==436
    z,I,C=cert_low(24,26)
    assert len(I)==120 and len(C)==265
    assert list(solutions(J,C,[0]*512,265))==[()]

def test_distributions():
    for d in (41,43):
        good=[]
        for x in range(d+1):
            for y in range(x,d+1,2):
                if x+y<26:continue
                for t in range(y,d+1,2):
                    l=d-x-y-t
                    if l>=0 and x+l>=15:
                        good.append((l,x,y,t))
        print(d,'admissible distributions',good)
        assert set(good)==({(2,13,13,13)} if d==41 else {(1,14,14,14),(2,13,13,15),(3,12,14,14),(4,13,13,13)})

if __name__=='__main__':
    if not __debug__:raise SystemExit('Enable assertions.')
    test_dual()
    test_low()
    test_distributions()
    print('All arithmetic checks passed.')

def switched():
    for x in [74,81,124,137,164,191,271,276,290,471,481,506]:
        F[x]*=-1
        for row in A:row[x]*=-1
    s[:]=list(map(sum,A))
    z,v,U=certificate('e26')
    T=sum(map(abs,z))
    assert (T,U)==(499999997,100000005) and sum(a*b for a,b in zip(s,z))==28*T
    assert v[146]*F[146]==T and max(abs(x)for i,x in enumerate(v) if i!=146)==176144777
    assert 2*T-176144777>7*U and 2*T>9*U
    I=[i for i,x in enumerate(z) if x]
    C=[i for i,x in enumerate(v) if U-x<=10*U-2*T]
    assert min(abs(z[i]) for i in I)>10*U-2*T
    opts=list(solutions(I,C,[2*((x>0)-(x<0)) for x in z],88))
    assert Counter(max(abs(t-sum(row[x] for x in l)) for row,t in zip(A,s)) for l in opts)=={30:21,38:6}
    z,v,U=certificate('e146')
    D=sum((t-row[146]*F[146])*b-26*abs(b) for row,t,b in zip(A,s,z))
    assert (U,D)==(100000006,799999998) and 7*U<D
    print('Switched pair, exceptional direction. U, D',U,D)
    for k in (25,24):
        z,v,U=certificate('e'+str(k))
        D=sum(a*y-k*abs(y) for a,y in zip(s,z))
        assert D>(14 if k==25 else 25)*U
        print('Switched pair, cap, U, D',k,U,D)

if __name__=='__main__':
    switched()
    print('Switched checks passed.')
