"""Integer checks for d >= 3 and zero internal cubic at weight 1280."""
from itertools import combinations

def counts(d):
    # Two arrays of inactive and active multiplicities (zero, low, high).
    r = 16 >> d
    v = ([0]*10+[1]*6 if d==4 else [0]*3+[1]*4+[2])
    profiles = set()
    for z in [None,*set(v)]:
        w = v.copy()
        if z is not None:
            w.remove(z)
        for h in range(len(w)+1):
            for f in set(map(sum,combinations(w,h))):
                i, j = z or 0, 0 if z is None else r-z
                profiles.add(((i,6-i-f,f),(j,10-j-r*h+f,r*h-f)))
    return profiles

def profiles(d,K):
    r = 16 >> d
    allowed = {0,4,6,7,*range(8,17)}
    for F,A in counts(d):
        f = F[2]+A[2]
        if f not in allowed:
            continue
        for z in [0,r]:
            for h in range(0,17-z,r):
                if h not in allowed:
                    continue
                J = (z,16-z-h,h)
                if z and F[0]+A[0] and f!=h:
                    continue
                if (f==0) != (h==0):
                    if max(f,h) not in [8,12,14,15,16]:
                        continue
                    if f==8 and F[2] not in [2,4]:
                        continue
                cost = 16+sum(t*(u+v) for t,u,v in
                              zip([96*K,224,336],J,F))
                cost += A[0]*(320+96*K)+A[1]*(64+96*K)+A[2]*112*(1-K)
                if cost > 5824:
                    continue
                shifted = cost-A[0]*320-A[1]*64-A[2]*16*(1-K)
                if K or f or h:
                    assert shifted>=4816
                yield J,F,A,5824-cost

def verify(d):
    r = 16 >> d
    mixed = []
    for J,F,A,b in profiles(d,1):
        f,h = F[2]+A[2], J[2]
        assert 112*max(A[2]-r,0)>b   # nondecomposable common top
        # Decomposable common top with support W.  At least one of
        # the two maps has some values outside the forms on W.
        assert 48*max(0,8-h)+112*max(0,A[2]-6)>b # direction outside
        assert 112*A[2]>b or F[0]+A[0]  # F always outside
        if not J[0] and (h or d!=4):
            assert 48*J[1]>b            # J always outside
        # Both inside.  The two scalar Pfaffians have common polar.
        if d==4:
            if h not in [4,6,8,10,12] or f not in [4,6,8,10,12]:
                continue
            if (h%4==0)!=(f%4==0):
                continue
        elif h==0 and f not in [0,8]:
            continue
        assert min(448,672-112*min(3,F[2]))>b
    for J,F,A,b in profiles(d,0):
        f,h = F[2]+A[2], J[2]
        if f or h:
            mixed.append((d,h,f,b))
            assert J[0]+F[0]+A[0]>0
            if (h,f)==(6,6):
                assert d==3 and b<=176 and J[0] and F[0]+A[0]
            else:
                assert (h,f) in [(4,4),(0,8)]
                assert min(448 if b<448 else 672,672-112*min(3,F[2]))>b
                assert b<448+224
        else:
            if J[0] and F[0]+A[0]:
                assert b<=(1136 if d==3 else 688)
                if b>=1120:
                    assert F[0]==2 and b==1136
            elif J[0]+F[0]+A[0]:
                assert b<=(688 if d==3 else 464)
            else:
                assert b==240
    print('d =',d,'nonempty high sets with K = 0',sorted(set(mixed)))

def rank(rows):
    basis = {}
    for x in rows:
        while x and x.bit_length() in basis:
            x ^= basis[x.bit_length()]
        if x:
            basis[x.bit_length()] = x
    return len(basis)

def verify_star(d):
    # Dimension of vector polynomials L of degree <= 2 satisfying
    # L(x) in <beta(x)> except on E.  Affine multiples already give 5.
    q = [sum(int(x&m==m)<<i for i,m in enumerate(
                y for y in range(16) if y.bit_count()<=2)) for x in range(16)]
    for c in (0,1):
        n = d+c
        for E in combinations(range(16),2):
            if d==3 and (E[0]^E[1])==8:
                continue
            rows = []
            for x in range(16):
                if x in E:
                    continue
                beta = (x&((1<<d)-1)) | (c<<d)
                for a in range(1,1<<n):
                    if (a&beta).bit_count()%2==0:
                        rows.append(sum(q[x]<<(11*i) for i in range(n) if a>>i&1))
            assert 11*n-rank(rows)==5
    print('d =',d,'star dimension check passed')

if __name__=='__main__':
    for d in (3,4):
        verify(d)
        verify_star(d)
