"""Local exclusion at the Kavut–Yücel product witness, using exact integer arithmetic.
Requires the accompanying dual coefficients and Python 3.10+.
"""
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

def solutions(rows,cols,sign,p=1009):
    """All binary solutions after weakening the equations modulo the prime p."""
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
    print(len(rows),'rows,',len(cols),'columns, rank',len(pivots),'modulo',p)
    for guess in product((0,1),repeat=len(free)):
        m = dict(zip(free,guess))
        for j,row in zip(pivots,matrix):
            m[j] = (row[-1]-sum(row[i]*m[i] for i in free)) % p
        if all(x<=1 for x in m.values()):
            yield tuple(cols[i] for i in sorted(m) if m[i])

def bound(B,filename):
    z = list(map(int,Path(__file__).with_name(filename).read_text().split()))
    assert len(z)==N
    v = [sum(z[u]*A[u][x] for u in X) for x in X]
    D = sum(2*z[u]*s[u]-B*abs(z[u]) for u in X)
    U = max(v)
    M = max(map(abs,v))
    assert U>0
    print('B, D, U, M:',B,D,U,M)
    d_even = 2*((D+2*U-1)//(2*U))
    d_odd = 1+2*((D-M-U+2*U-1)//(2*U))
    print('Initial lower bounds (even, odd):',d_even,d_odd)
    if B==48:
        assert (d_even,d_odd)==(52,41)
        return
    assert (d_even,d_odd)==(20,15)
    E = max(d_even*U-D,d_odd*U+M-D)
    print('Maximum slack',E)
    cols = [x for x in X if v[x]>=U-E]
    rows = [u for u in X if abs(z[u])>E]
    sign = [(a>0)-(a<0) for a in z]
    assert all(s[u]==28*sign[u] for u in rows)
    assert [(x,t) for x in X for t in (-1,1) if t*v[x]>=M-E] == [(146,-1)]
    assert all(A[u][146]==-sign[u] for u in rows)
    assert all(v[x]>0 for x in cols)
    assert list(solutions(rows,cols,[0]*N)) == [()]
    options = list(solutions(rows,cols,sign))
    assert len(options)==6 and all(len(t)==5 for t in options)
    print('Candidate changes in each ordinary layer:',options)
    spectra = [[s[u]-2*sum(A[u][x] for x in t) for u in X] for t in options]
    for d in (15,20):
        def peaks():
            for indices in product(range(6),repeat=d//5):
                choice = [spectra[i] for i in indices]+([s] if d==15 else [])
                yield max(abs(sum(four)-2*a) for four in zip(*choice) for a in four)
        actual = min(peaks())
        print('d =',d,'number tested',6**(d//5),'smallest peak',actual)
        assert actual > (54 if d==15 else 52)
    # At distance 17 the adjustment is fixed and ordinary layers
    # together have at most 17 changes. Check the thresholds in the proof.
    assert [(x,t) for x in X for t in (-1,1) if t*v[x]>=D-17*U] == [(146,-1)]
    assert set(rows)=={u for u in X if z[u]}
    T=sum(map(abs,z))
    assert D==4*T and 17*U < 4*T and 14*U < 3*T
    slack=max(15*U-3*T,5*U-T)
    assert slack<=E and min(abs(z[u]) for u in rows)>slack
    assert len({tuple(t*A[u][x] for u in rows) for x in X for t in (-1,1)})==1024
    pairs=[max(abs(a)+abs(b) for a,b in zip(s,r)) for r in spectra]
    print('d = 17, T, slack, two-layer bounds',T,slack,pairs)
    assert min(pairs)>54
    print('Strengthened lower bounds (even, odd): 22 19')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Assertions are required.')
    bound(48,'dual48.txt')
    bound(52,'dual52.txt')
