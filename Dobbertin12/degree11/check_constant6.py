"""Exact scalar tests for the balanced rank-six constant case."""
from fractions import Fraction as Q
from functools import lru_cache
from math import isqrt

def beta(n):
    k=isqrt(n)
    if (k^n)&1:
        k-=1
    return k+Q(n-k*k,2*k+2)

@lru_cache(None)
def charge(count,n):
    if count==1:
        return max(0,18*n-64*beta(n))
    return min(charge(1,i)+charge(count-1,n-i) for i in range(n+1))

def zero(n):
    return max(0,17*n-32*beta(n))

def pareto(rows):
    out=[]
    best=[-1]*1025
    for l,x,y in sorted(set(rows), key=lambda r:(r[0],r[1],-r[2])):
        if best[x]>=y:
            continue
        out.append((l,x,y))
        while x<len(best) and best[x]<y:
            best[x]=y
            x+=1
    return out

def data(affine):
    out=set()
    for i in ([0] if affine else [1,2,3]):
        for u in range(3-i,4):
            for B in (0,128>>i,-128>>i):
                if B==128:
                    continue
                for C in (0,128>>u,-128>>u):
                    if B*C and i+u==3:
                        continue
                    if not i and B and C:
                        continue
                    if not u and C and B:
                        continue
                    x=(128-B-C)//4
                    y=(128-B+C)//4
                    if 0<x<=64 and 0<=y<=64:
                        out.add(((128-(128>>i))//2,x,y))
    return pareto(out)

@lru_cache(None)
def bounds(n,affine):
    if n==0:
        return [(0,0,0)]
    return pareto((l+a,x+b,y+c)
                  for l,x,y in bounds(n-1,affine) for a,b,c in data(affine))

def ceildiv(a,b):
    return (a+b-1)//b

def search(h,r):
    N=1<<h
    Z=1<<(h-r)
    floors=[16,11,14,15,16]
    cost={}
    for l,x,y in bounds(N-Z,False):
        for a,b,c in bounds(Z-1,True):
            # j and f in quarter units.
            J=max(ceildiv(2*(l+a),N),4*floors[r])
            F=max(ceildiv(2*(x+b),N),4*[0,7,11,13,14][h-r])
            t=max(0,64-(2*(y+c))//N)
            cost[t]=min(cost.get(t,1000),J+F)
    return {t for t in range(65)
            if 14*min((v for z,v in cost.items() if z<=t),default=1000)
               +4+zero(t)+charge(N-1,64-t)<=41*32}

def onhalf(r):
    out={}
    for j2 in range([0,22,28][r],34):
        for a in [28,32,36]:
            for u in range(37):
                if 14*(2*j2+a+u)+4>41*32:
                    break
                for t in range(a+1):
                    net=zero(t)+charge((1<<r)-1,a-t)+charge(1<<r,64-a)
                    if 14*(2*j2+a+u)+4+net<=41*32:
                        p=out.setdefault((j2,a),{})
                        p[u]=max(p.get(u,-1),t)
    return out

print('Balanced scalar bounds', data(True), data(False))
cases={(h,r) for h in range(1,5) for r in range(h+1) if search(h,r)}
print('Remaining dimension pairs',sorted(cases))
assert cases=={(2,1),(3,1),(3,2)}
for r in (1,2):
    result=onhalf(r)
    print('Affine half, r =',r, 'maximum zeros by (twice J, inactive count) and u',result)
