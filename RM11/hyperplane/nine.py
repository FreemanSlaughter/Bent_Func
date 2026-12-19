"""Independent integer checks of the nine-flat argument."""
from collections import Counter
from itertools import combinations, product

def walsh(v):
    a=list(v)
    stride=1
    while stride < len(a):
        for i in range(len(a)):
            if not i & stride:
                a[i],a[i+stride]=a[i]+a[i+stride],a[i]-a[i+stride]
        stride*=2
    return a

def check():
    survivors=[]
    for k in (2,4,6):
        for r in range((k-1).bit_length(),k):
            n=1<<r
            basis=[0]+[1<<i for i in range(r)]
            choices=sorted(set(range(n))-set(basis))
            counts=Counter()
            for extra in combinations(choices,k-r-1):
                for signs in product((1,-1),repeat=len(extra)):
                    h=[int(i in basis) for i in range(n)]
                    for i,s in zip(extra,signs):
                        h[i]=s
                    b=[(1-x)%3-1 for x in walsh(h)]
                    q=sum(x*x for x in b)
                    assert (q-n*k)%3==0
                    counts[q]+=1
                    if (1024*q-(576-k)*n)**2 > 64*n*q*(9*n-8*k):
                        continue
                    assert (k,n,q)==(6,16,9)
                    survivors.append(tuple(h))
                    totals=set()
                    for free in product((-3,3),repeat=n-k):
                        values=iter(free)
                        P=[-x if x else next(values) for x in h]
                        a=walsh(P)
                        if any(y and not x for x,y in zip(b,a)):
                            continue
                        totals.add(sum(x*y for x,y in zip(b,a)))
                    assert totals=={-96,48}
                    assert (2*q*512-(576-k)*n)//8==12
            print(k,n,sorted(counts.items()))
    assert len(survivors)==10
    print("All 10 normalized survivors fail the exact moment identity.")

def check_eight():
    for r,expected in ((3, set()), (4,set()), (5,{16,19}), (6,{38,41}), (7,{85})):
        n=1<<r
        basis=[0]+[1<<i for i in range(r)]
        choices=sorted(set(range(n))-set(basis))
        count=0
        allowed=set()
        for extra in combinations(choices,7-r):
            for signs in product((1,-1),repeat=7-r):
                count+=1
                h=[int(i in basis) for i in range(n)]
                for i,s in zip(extra,signs):
                    h[i]=s
                b=[(1-x)%3-1 for x in walsh(h)]
                q=sum(x*x for x in b)
                if (1024*q-568*n)**2 > 64*n*q*(9*n-64):
                    continue
                c=walsh(b)
                if abs(128*q-71*n+sum(v*x for v,x in zip(c,h))) <= 3*sum(abs(v) for v,x in zip(c,h) if not x):
                    allowed.add(q)
        assert allowed==expected
        print("Eight sites, dimension",r,"normalized choices",count,"q left",sorted(allowed))

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    check()
    check_eight()
