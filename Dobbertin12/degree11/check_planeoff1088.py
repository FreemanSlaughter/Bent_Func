"""Two-dimensional variation with no zero matrix of F. See planeoff1088.md."""
from itertools import product
from functools import lru_cache
from check_mv8 import main, pset, cost
from check_off1088 import triangular

@lru_cache(None)
def charge(r,n,i,j,k):
    row=pset(2,r,n,i,j)
    if k<2:
        return min(7*p+5*(n-q)+6*abs(q-k*n) for p,q in row)
    ks=[q for p,q in pset(2,r,n,0,r) if p+q==32]
    return min(7*p+5*(n-q)+6*y
               for p,q in row for s,y in row for m in ks
               if triangular(p,s,32-m,64-n) and triangular(q,y,m,n))

def costs(f,r):
    counts=(40,32,32,32) if r==2 else (28,36,36,36)
    old=new=margin=9999
    for b in range(4):
        args=list(zip(counts,f[b:]+f[:b]))
        margin=min(margin,sum(min(p+5*(n-q) for p,q in pset(2,r,n,i,j))
                              for n,(i,j) in args))
        for ks in list(product((0,1),repeat=4))+[(2,2,2,2)]:
            pars=list(zip(args,ks))
            old=min(old,sum(cost(2,r,n,i,j,k) for (n,(i,j)),k in pars))
            if sum(ks)%2==0:
                new=min(new,sum(charge(r,n,i,j,k) for (n,(i,j)),k in pars))
    return old,new,margin

def check(r):
    left=[]
    for p,h,j0,f0,n,f,j,row in main(2,r,1,0,1):
        old,new,m=costs(f,r)
        if p-old+new<=3264:
            fmt=lambda a: ''.join(str(i)+str(k) for i,k in a)
            left.append((p-old+new,new,m,h,j0,fmt(f),fmt(j),fmt(row)))
    print('price F-extra min-p+5a dim J0 F J all')
    for x in sorted(left):
        print(*x)

if __name__=='__main__':
    check(2)
    check(3)
