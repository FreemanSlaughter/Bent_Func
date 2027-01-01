"""Balanced class line 0A at weight 1152. Denominator 56 unless specified."""
from functools import lru_cache as cache
from itertools import product

def span(b):
    s=[0]
    for v in b:s+=[x^v for x in s]
    return s

V=[sum((x>>i&1)<<x for x in range(32)) for i in range(5)]
mask=(1<<32)-1
A=span(V+[mask])
Q=(V[0]&V[1])^(V[2]&V[3])
B={(x&y)^z for x in A for y in A for z in A}-set(A)
assert len(B)==64*155
parts={}
Ts={12:mask^Q,16:Q^V[4]}
for n,T in Ts.items():
    for i,row in [(0,A),(1,B)]:
        parts[n,i]={((y&~T).bit_count(),(y&T).bit_count()) for y in row}
    parts[n,2]={(h,w) for h in range(0,n+1,2) for w in range(0,33-n,2)
                if h+w in (12,16,20)}

@cache(None)
def vrows(n,i,j,k):
    rows=set()
    for r,s,t in product(parts[n,i],parts[n,j],parts[n,k]):
        v0=(r[0]+s[0]+t[0])//2
        v1=(r[1]+s[1]+t[1])//2
        a=(n-v0,v0-s[0],v0-r[0],v0-t[0])
        b=(32-n-v1,v1-s[1],v1-r[1],v1-t[1])
        if min(*a,*b)>=0:rows.add((a,b))
    return rows

@cache(None)
def labels(n,d,r):
    s=set().union(*(parts[n,i] for i in range(r+1)))
    slopes=(0,1,2,4,6,8,12,16,24,32)
    bounds={a:max(4*y-a*x for x,y in s)*(2**d-1) for a in slopes}
    return {(i,j) for i in range(n+1) for j in range(33-n)
            if all((4*j-a*i)*2**(d-1)<=bounds[a] for a in slopes)}

@cache(None)
def extra(n,d,r,i,j):
    w=18 if d==3 else 14
    return min(14*max(0,x-i)+w*max(0,j-y) for x,y in labels(n,d,r))

def jcost(H,R,S):
    c=[0,8,12]
    W=sum(c[i] for i in H)//2
    y=max(c[R],W)
    if S and R>S:y=max(y,14)
    a=max(7*W+14*y,84)
    b=max(7*(max(W,c[S])+c[H[1]]),56)
    if W==0:b=max(b,[0,112,168][S])
    return max(924,672+a+b)

rest=set()
for H in product(range(3),repeat=3):
    if 2*max(H)>sum(H):continue
    for R in range(3):
      for S in range(R+1):
        J=jcost(H,R,S)
        for n,K in product((12,16),range(4)):
            m=28-n
            zs=[(21*(n-a[0])+5*b[0]+6*(32-n-b[K])+extra(n,3,R,n-a[0],b[0]),a,b)
                for a,b in vrows(n,*H)]
            ys=[(7*a[0]+14*(a[2]+a[3])+5*b[0]+6*(32-m-b[K])+extra(m,2,S,m-a[1],b[1]),a,b)
                for a,b in vrows(m,*H)]
            allowance=1444-J-7*n-14*m
            if min(zs)[0]+min(ys)[0]>allowance: continue
            assert H[1]==0 and H[0]==H[2]
            i=H[0]
            if i==1:
                assert K==1 and R<=2 and S<=1
                assert all(not sum(a[2:]+b[2:]) for c,a,b in ys
                           if c+min(zs)[0]<=allowance)
                assert min(zs)[0]>=(108 if n==12 else 128)
                assert min(ys)[0]>=(64 if n==16 else 64)
            for c,a,b in zs:
                if c+min(ys)[0]>allowance:continue
                assert not sum(a[2:]+b[2:])
                margin=allowance-min(ys)[0]-(21*a[1]+5*b[0]+6*(32-n-b[K]))
                if i==0:
                    if R==S==1:
                        assert (n,K,a[1],b[1])==(16,1,6,10) and margin<=6
                    else:
                        assert (R,S,n,K,a[1],b[1])==(2,0,16,0,0,0) and margin<=24
                if i==2:
                    assert K==1 and a[1]+b[0]<8
                    assert margin<=(44 if n==12 else 72)
                    assert min(ys)[0]>=84
                rest.add(i)
assert rest=={0,1,2}
print('Profile projections verified for all three half-ranks')

# Auxiliary comparisons at i=1 using affine labels.
spaces={0}
for d in range(1,4):
    spaces={x|y for x in spaces for y in A}
    if d==2:
        for n,T in Ts.items():
            target=128 if n==16 else 64
            for h in B:
                c=7*(~h&~T&mask).bit_count()+11*(~h&T).bit_count()
                if c<target:
                    assert all(c+14*((y^T)&h).bit_count()>=target for y in spaces)
    if d==3:
        T=Ts[16]
        for h in B:
            c=21*(h&~T).bit_count()+11*(~h&T).bit_count()
            if c<184:
                assert all(c+14*(y&~T&~h).bit_count()+18*(~y&T&~h).bit_count()>=184
                           for y in spaces)
            if c<=148:
                assert ((h&~T).bit_count(),(h&T).bit_count())==(4,12)
                assert all(14*(r&~h&~T).bit_count()+18*(~r&~h&T).bit_count()>=56
                           for r in B if (r^h) in B)
print('Affine and rank-two label refinements passed')
