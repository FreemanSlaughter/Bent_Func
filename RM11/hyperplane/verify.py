"""Numerical checks of the hyperplane inequalities, not a function search."""
from itertools import product
from collections import Counter

def row(y):
    u=(1-y)%3 - 1
    assert (y-2*u)%3 == 0
    v=(y-2*u)//3
    R=v+6*u
    assert R%4==3 and y==3*R-16*u
    alpha = (1-y)//4
    return (u,v,R,(v*v-1)//8,(1+u+alpha*(alpha+1)//2)%2)

def distributions(m):
    M = 576-m//2
    budget=(30*m-768)//8
    indices = [y for y in range(-m//2,m//2+1) if y%4==1]
    out = [y for y in indices if row(y)[3]]
    def counts(i,left,h):
        if i == len(out):
            if left==0:
                vacants=1024-M-sum(n for y,n in h.items() if row(y)[0]==0)
                sigma=M-sum(n for y,n in h.items() if row(y)[0]!=0)
                difference=-384-m-sum(n*row(y)[0]*row(y)[1] for y,n in h.items())
                if (sigma+difference)%2: return
                d = h.copy()
                d[-3],d[1],d[5]=vacants,(sigma-difference)//2,(sigma+difference)//2
                if min(d.values())>=0: yield Counter(d)
            return
        y = out[i]
        cost = row(y)[3]
        for n in range(left//cost+1):
            h[y]=n
            yield from counts(i+1,left-n*cost,h)
    yield from counts(0,budget,{})

def check():
    for m in (28,32):
        count=0
        options=set()
        for h in distributions(m):
            count+=1
            def dot(j):
                return sum(row(y)[j]*n for y,n in h.items())
            a,c,e=dot(0),dot(2),dot(4)
            mass=sum(y*n for y,n in h.items())
            assert sum(h.values())==1024 and sum(y*y*n for y,n in h.items())==256*m
            if m==28:
                assert c<=-2120 and e<=9
                continue
            L=h[13]+h[-7]-2*h[-11]-h[-15]
            B=h[-11]+h[-15]
            assert L+3*B<=24 and a==-416+4*(L+B)
            assert c==-2304+16*L<=-1920 and mass==-256-16*L-64*B
            assert e==L+2*B
            if c==-2048:
                assert B<=2 and -mass//32>=16
            if e>=12 and (mass+512)%64==0 and mass>=-512:
                p=(mass+512)//32
                assert L==16-2*p-4*B
                assert 224+2*L==512+c//8
                options.add((p,B,e))
        print("m =",m,"nonnegative profiles from the numerical identities",count)
        if m==32:
            assert options=={(0,0,16),(0,1,14),(0,2,12),(2,0,12)}
            print("rank 10 necessary triples",sorted(options))
    # Rank-eight split. Multiplying all four entries by the
    # common quadratic sign changes no absolute values.
    for a,b,c,d in product([-9,-5,-1,3,7],repeat=4):
        if a+b+c+d!=-8: continue
        V=(a+b-c-d)//4
        assert V%2 and abs(V)<=7
        if min(a,b,c,d)>=-5: assert abs(V)<=3
        assert (1 if V%4==1 else -1)*V == (3-V*V)//2 + 16*(abs(V)>3)
    print("All arithmetic checks passed.")

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
