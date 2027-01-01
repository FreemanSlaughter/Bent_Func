"""Last zero-internal-cubic cases in rank four. All arithmetic integral."""
from collections import Counter
from functools import lru_cache
from itertools import combinations, product

Y = range(8)
W = [0,0,64,128,184,232]
beta6 = [0,6,6,9,12,12,14]

def dot(x,y):
    return (x&y).bit_count() & 1

def label_maps(d):
    # Linear maps via their row spaces. A nonlinear map has one
    # extra component, with any linear part, carrying the line indicator.
    bases = [(),*( (a,) for a in range(1,8) )]
    bases += [(a,b) for a,b in combinations(range(1,8),2) if b<a^b]
    assert len(bases)==15
    for B in [*bases,(1,2,4)]:
        f = [sum(dot(x,b)<<i for i,b in enumerate(B)) for x in Y]
        yield 0,f
        if d and len(B)<3:
            for a in Y:
                yield 1,[f[x] | ((dot(x,a) ^ (x==0 or x==d)) << 2) for x in Y]

@lru_cache(None)
def sides(k,n,K,t,d):
    inactive = {0,2,4,7} if n==4 else {6,7}
    q = 8-n
    planes = [[x for x in Y if dot(x,r)==b] for r in range(1,8)
              if not dot(d,r) for b in range(2)]
    out = set()
    for nonlinear,f in label_maps(d):
        rank = len(set(f)).bit_length()-1 if not nonlinear else -1
        if t==0:
            w = 2*W[k+rank]
            if rank==0 or (rank==1 and sum(f[x]==0 for x in inactive)%2):
                w += W[k+rank+1]-W[k+rank]
        else:
            w = 0
            for plane in planes:
                r = len(set(f[x] for x in plane)).bit_length()-1
                w += 2*W[k+r]
                if not r and len(set(plane)&inactive)%2:
                    w += W[k+1]-W[k]
        spec = Counter(f[x] for x in Y if x not in inactive)
        sizes = list(spec.values())
        for z in [*set(f),-1]:
            # z is the frequency label carrying internal frequency zero.
            m = sum(f[x]!=z for x in inactive)
            h = [0,32,48][k]*n+[64,32,16][k]*m
            shift3 = (128<<k)*sum(beta6[i] for i in sizes)-(128>>k)*beta6[spec[z]]
            shift3 += (96>>(2*k))*spec[z]
            minimum = [320,64,112][k] if not K else [416,160,0][k]
            active = 3*q*minimum
            if K and k==2:
                active += 3*128*sizes.count(2)
            p = 8*q*int(K!=(k>=2))
            active = max(active,3*(576*q+12*p)-shift3)
            out.add((rank,m,h,w,active,shift3,p,nonlinear))
    return sorted(out)

def parameters():
    for K in [0,1]:
        for a,b in [(0,1),(1,1),(1,2),(2,2)]:
            if K and b<2:
                continue
            V = {(0,1):2,(1,1):3,(1,2):4,(2,2):5-K}[a,b]
            for n in (2,4):
                yield K,a,b,n,V

def outside_support(j):
    return 8-(8>>j)

def large_odd():
    # At least three nonzero linear-vector cells on alpha=0, or
    # constant-one exceptions of at least the same aggregate cost.
    for K,a,b,n,V in parameters():
        for j,m,o in product(range(8),range(n+1),range(7-n)):
            odd = 256*7+768*K+3*(448-96*K)+224*max(0,outside_support(j)-3)
            def charge(k,h,t):
                active = [320,64,112][k] if not K else [416,160,0][k]
                weight = [0,32,48][k]*h+[64,32,16][k]*t
                return (7*weight+(8-h)*active,
                        7*weight+(8-h)*96*int(K!=(k>=2)))
            u,x = charge(a,n,m)
            v,y = charge(b,6-n,o)
            if 16+odd+u+v>5824:
                continue
            s = min(7,V+j+max(0,m+o-1))
            minimum = 16+odd+x+y
            assert ((minimum-64)**2>256**2*10*(1<<s) or
                    minimum>64+256*((8-n)*(1<<a)+(2+n)*(1<<b)))

def check():
    for K,a,b,n,V in parameters():
        tested = 0
        for t,j in product(range(3),range(8)):
            n1 = max(0,outside_support(j)-2*int(t==2))
            extra = [max(448,224*n1),896-96*K+224*n1,896-192*K+224*n1][t]
            if extra>2032:
                continue
            for d in ([0] if t<2 else range(1,8)):
                for left,right in product(sides(a,n,K,t,d),sides(b,6-n,K,t,d)):
                    r,m,h,w,u,x,p,e = left
                    r1,m1,h1,w1,u1,x1,p1,e1 = right
                    if j==0:
                        if (a,b) in [(0,1),(1,2)] and e1:
                            continue
                        if K and a==b==2 and (e or e1 or r!=r1):
                            continue
                    tested += 1
                    h += h1
                    s = min(7,V+j+max(0,m+m1-1))
                    # Both costs in thirds.
                    base = 16+7*(h+256)+768*K+extra
                    unshift = 3*base+u+u1
                    shift = 3*(base+12*(p+p1))
                    if unshift>3*5824 or shift>3*64+x+x1:
                        continue
                    # L = (w+w1)/[4,64,32][t]. Deficit scaled by 2048.
                    g = [512,32,64][t]*(w+w1)
                    c = [512,448,384][t]
                    y = h+2*(p+p1)
                    z = 8*(8-t)*K
                    deficit = max(0,g-c*y-2*(1024-y)*z)
                    gain = 2*max(c,1024-y)
                    extra3 = 36*deficit
                    low = shift*gain+extra3
                    assert (unshift*gain+extra3>3*5824*gain or
                            low>(3*64+x+x1)*gain or
                            (low-3*64*gain)**2>(3*256*gain)**2*10*(1<<s)), (
                                K,a,b,n,t,j,d,left,right)
        print('K, half-ranks, first inactive count, cases',K,a,b,n,tested,flush=True)

if __name__=='__main__':
    large_odd()
    check()
