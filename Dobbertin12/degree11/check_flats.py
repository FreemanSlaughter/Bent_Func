"""Test the remaining triples by translating to a seven-flat."""
from collections import Counter
from functools import lru_cache
A=[list(map(int,l.split()[2:])) for l in open('orbits.txt') if l.startswith('9 ')]
pairs=[x for x in range(512) if x.bit_count()==2]
def quad(v,terms):
 return sum(v&t==t for t in terms)%2
def ranks(id,q,B):
 L=A[id]+[p for j,p in enumerate(pairs) if q>>j&1]
 d,e=B
 assert all(t&(d|e) for t in A[id]) and d.bit_count()==e.bit_count()==1 and d!=e
 b1=d&-d;b2=e&-e
 basis=[v^(b1 if v&d else 0)^(b2 if v&e else 0) for v in [1<<i for i in range(9)] if v!=b1 and v!=b2]
 def rk(x):
    u=[quad(x^v,L)^quad(x,L) for v in basis]
    mat=[sum((quad(x^v^w,L)^quad(x,L)^u[i]^u[j])<<j for j,w in enumerate(basis)) for i,v in enumerate(basis)]
    piv={}
    for y in mat:
        while y:
            p=y&-y
            if p in piv:y^=piv[p]
            else:piv[p]=y;break
    return len(piv)//2
 return [rk(x)for x in (0,b1,b2,b1^b2)]
@lru_cache(None)
def afford(id,v,q,w):
    L=A[id]+[p for j,p in enumerate(pairs) if q>>j&1]
    g=[sum(x&y==y for y in L)%2 for x in range(512)]
    planes=[(1,256),(2,256),(128,256)]if id==7 else [(128,256)]
    data=[]
    for d,e in planes:
        r=ranks(id,v,(d,e))
        data.append((sum([0,0,8,16][x] for x in r), d,e))
    rr=[]
    V=[1-2*x for x in g]
    for l in range(9):
        for x in range(512):
            if (x>>l)&1:continue
            y=x^(1<<l);V[x],V[y]=V[x]+V[y],V[x]-V[y]
    assert 256-max(map(abs,V))//2==w and w+32<256  # larger constant choice costs too much
    for idx,z in enumerate(V):
        m=256-abs(z)//2
        if m>=w+32:continue
        H=[t^((x&idx).bit_count()%2)^(z<0) for x,t in enumerate(g)]
        best=0
        for W,d,e in data:
            if len({(x&d,x&e) for x in range(512) if H[x]})<4:best=max(best,W)
        rr.append((m-w,best))
    return rr
def pen(op,p):
 return min([112*32]+[112*r+192*max(0,(s-p+3)//4) for r,s in op])
stats=Counter()
margins={}
for line in open('pending'):
    i,x,y,z,v,w,p,e,g,q,r,t=map(int,line.split())
    assert i in (6,7,16) and v==q^r^t and g==106240-3*e-112*(2*x+2*y+z)
    a,b=afford(i,v,q,x),afford(i,v,r,y)
    for E in range(e,e+g//3+1,128):
        limit=2*(E//448)
        margin=3*(E-e)+2*(pen(a,limit)+pen(b,limit))-g
        assert margin>0
        margins[i]=min(margins.get(i,margin),margin)
    stats[i]+=1
assert stats=={6:4,7:81,16:3}
print('Triples excluded by flats',dict(stats),'minimum positive margins',margins)
