"""Weight 1280, constant matrices. Small exact checks on four-bit indices."""
from itertools import combinations, combinations_with_replacement, product
X=range(16)
def dot(x,y):
    return (x&y).bit_count()%2
T=[int(x&3!=0)^int(x&12==12) for x in X]
A0=[x for x in X if not T[x]]
A1=[x for x in X if T[x]]
W=[0,0,64,128,184,232]
beta12=[0,12,12,18,24,24,28,30,32,36,36]
def low():
    # At least four nonzero internal coefficients in J.
    keep=set()
    for n in (4,6,7,8):
        for m in range(7):
            cost=16+448*n+224*(6+m)
            if cost+640>5824:
                continue
            i=max(0,m-1)
            j={4:1,6:2,7:3,8:4}[n]
            for s in range(1,min(10,1<<(i+j))+1):
                for p in combinations_with_replacement(range(1,11),s):
                    if sum(p)!=10:
                        continue
                    ub=64*12+512*sum(beta12[t] for t in p)
                    for u in range((5824-cost-640)//896+1):
                        # Additional J constant cells, disjoint matching after translation.
                        count=(10*(16-n-u)+15)//16
                        pairs=min(count//2,max(0,count-max(p)))
                        if 12*(cost+896*u+192*pairs)<=ub:
                            keep.add((n,m,s,u))
    print('Low profiles',sorted(keep))
    assert keep=={(4,4,10,0),(4,5,10,0)}
def lower(H,L,k):
    vals=set(L[x]for x in H)
    r=len(vals).bit_length()-1
    w=2*W[k+r]
    if r<=1:
        fiber=[x for x in H if L[x]==L[H[0]]]
        if r==0 or sum(T[x]for x in fiber)%2:
            w+=W[k+r+1]-W[k+r]
    return w

def test(p,k):
    H=[[x for x in X if dot(x,c)==b] for c in X[1:]
       if len(set(dot(x,c)for x in p))==1 for b in [0,1]]
    assert len(H)==6
    # Rank-four case: v=0 or v=e1 by choice of radical coordinates.
    n=0
    for vv in [0,1]:
        for u in product(range(8),repeat=5):
            L=[u[0]^(u[1] if x&1 else 0)^(u[2] if x&2 else 0)^
               (u[3] if x&4 else 0)^(u[4] if x&8 else 0)^
               (vv if x in p else 0) for x in X]
            h=288+16*sum(bool(L[x])for x in A0)
            z=0
            for label in {L[x]for x in A1}:
                active=[x for x in A1 if L[x]==label]
                z+=beta12[len(active)]
                if len(active)==4 and active[0]^active[1]^active[2]^active[3]:
                    z-=6
            room=min(5824,(64*12+1024*z)//12)-16-7*(h+256)
            if room<12*80:
                continue
            n+=1
            ell8=sum(lower(Y,L,k)for Y in H)
            for least_a,least_b in [(80,0),(0,96)]:
                b=room//12-least_a
                if b<least_b:
                    continue
                # The maximum at fixed a+b occurs at an endpoint by convexity.
                for b0 in (b,least_b):
                    a0=room//12-b0
                    assert (768-b0)*(2*a0+h)+2048*b0<256*ell8,(p,L,h,room,ell8)
    return n

if __name__=='__main__':
    low()
    planes={sum(x in A0 for x in p):set(p) for p in combinations(X,4)
            if p[0]^p[1]^p[2]^p[3]==0}
    assert len(planes)==4
    for p in planes.values():
        print('Plane',sorted(p),'tested',test(p,2))
