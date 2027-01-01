"""Weight 1088, matrix variation on a line with no zero matrix of F.
Run next to check_mv8.py. Sorted output retains overcounts."""
from functools import lru_cache
from check_mv8 import main, pset, cost

def triangular(x,y,z,m):
    return abs(x-y)<=z<=min(x+y,2*m-x-y)

@lru_cache(None)
def triples(n,i,j,varying):
    row=pset(1,3,n,i,j)
    if not varying:
        return {(7*p+5*(n-q)+6*abs(q-k*n),p+n-q,k) for p,q in row for k in (0,1)}
    ks=[k for u,k in pset(1,3,n,0,3) if u+k==64]
    return {(7*p+5*(n-q)+6*y,p+n-q,128-s-n+y)
               for p,q in row for s,y in row for k in ks
               if triangular(p,64-k,s,128-n) and triangular(q,k,y,n)}

def charge(n,i,j,varying):
    return min(triples(n,i,j,varying))[0]

def price(pairs,new):
    def one(n,i,j,b):
        if new:
            return charge(n,i,j,b)
        return cost(1,3,n,i,j,2) if b else min(cost(1,3,n,i,j,a) for a in (0,1))
    return min(sum(one(n,i,j,b) for n,(i,j) in zip([64,72],order))
               for order in [pairs,pairs[::-1]] for b in (False,True))

def fmt(row):
    return ''.join(str(i)+str(j) for i,j in row)

def check(off):
    left=[]
    for p,h,j0,f0,n,f,j,m in main(1,3,1,off,off+1):
        assert h<=2 and f0==n==0
        p+=price(f,True)-price(f,False)
        if h==2 and ((3,0) in m or any(i==1 for i,k in m)):
            p+=112*j.count((0,3))
        if p<=3264:
            left.append((p,h,j0,fmt(f),fmt(j),fmt(m)))
    print('price dim J0 F J all')
    for row in sorted(left):
        print(*row)

if __name__=='__main__':
    check(1)
    check(0)
    for n,m in [(64,288),(72,256)]:
        for varying in [False,True]:
            keep=sorted(t for t in triples(n,2,1,varying) if t[0]<=m+88)
            print('type 21, n, varying, triples',n,varying,keep)
