"""Independent direct summation checks of moments, on actual phase examples."""
from post_nine688 import *
from itertools import combinations
def rows(k):
    return [x for x in range(2048)if x.bit_count()<=k]
def rankprod(X,Y):
    return rank([int.from_bytes(v.tobytes(),'little') for v in np.packbits((X @ Y.T)&1,axis=1)])
def check(code,g):
    d,*a=map(int,(here/'high688_models.txt').read_text().splitlines()[code].split())
    assert d==9
    lib.init_moments((ct.c_int*len(a))(*a),len(a))
    q=set(a)
    q.symmetric_difference_update(m for i,m in enumerate(v for v in rows(2) if v.bit_count()==2)if g>>i&1)
    seen=sum(((X&m)==m).astype(int) for m in q)
    # One compatible lift with all the required high-degree coefficients.
    S=X[((seen//2)&1)==1]
    U=[None,None]+[np.vstack([(S&m)==m for m in rows(i)]).astype(np.uint8)for i in (2,3,4)]
    r=rankprod(U[3],U[3])+2*(1+rankprod(U[2],U[4])-rankprod(U[2],U[3]))
    assert r==lib.moment_floor(g) and r<=len(S)
    if g>>54 or not ((g>>36)&511) or not ((g>>45)&511):return
    x=par(S&((g>>36)&511))
    y=par(S&((g>>45)&511))
    f=256
    for i in range(4):
        def I(a):
            return np.vstack([np.vstack([((S&m)==m)*b for m in rows(a-1)])for b in (x^(i&1),y^(i>>1))]).astype(np.uint8)
        A=I(3)
        B=I(2)
        r=rankprod(A,U[3]);s=rankprod(A,A)
        u=rankprod(B,U[4]);t=rankprod(B,U[3])
        assert 2*(r+u-t)-s<=np.count_nonzero(x+2*y!=i)
        f=min(f,128+2*(r+u-t)-s)
    assert f==lib.punctured(g)
if __name__=='__main__':
    for j,g in [(0,140808490058368),(4,4503676937847312),(9,(1<<54)+42311)]:
        check(j,g)
    print('Direct moment cross-checks passed')
