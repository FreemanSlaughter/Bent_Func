"""Necessary rank/weight conditions in quadraticcells.md. Python 3, no packages."""
from functools import lru_cache
from itertools import combinations_with_replacement, product

R=range(5)
m=(0,0,32,64,92)          # norms of divided squares
w=(0,128,192,224,240)     # least quadratic weight
def witness(k):
    # Paired variables x_i,y_i. A cubic correction attaining m[k].
    answer=0
    for a in product((0,1), repeat=9):
        x,y=a[::2],a[1::2]
        answer+=sum(y[i]*y[j]*x[j]*(1-x[i]) for j in range(k) for i in range(j))%2
    return answer

def sizes(i,j):
    return [0]+[2**t for t in range(9) if i*j<=512*2**t and 2**t<=min(i,j)]

@lru_cache(None)
def histograms(k):
    a,b,c=[16>>u for u in k]
    i,j,l=[4**u for u in k]
    levels=[(a,)*4,(b,)*4,(c,)*4,(a+b,a+b,a-b,a-b),(b+c,b+c,b-c,b-c),
            (a+c,a+c,a-c,a-c),(a+b+c,a+b-c,a-b+c,abs(b+c-a))]
    result=set()
    for ij,jl,il in product(sizes(i,j),sizes(j,l),sizes(i,l)):
        for o in sizes(ij,l):
            counts=[i-ij-il+o,j-ij-jl+o,l-il-jl+o,ij-o,jl-o,il-o,o]
            if min(counts)<0 or sum(counts)>512:
                continue
            h=[0]*(a+b+c+1)
            for row,n in zip(levels,counts):
                for t in row:
                    h[t]+=n
            h[0]=2048-sum(h[1:])
            assert sum(h[t]*t*t for t in range(len(h)))==3072
            result.add(tuple(h))
    return result

@lru_cache(None)
def budget(k,b):
    best=0
    for h in histograms(k):
        left=1020+(b+511)//512
        total=0
        for t in range(len(h)-1,0,-1):
            used=min(left,h[t])
            total+=used*t
            left-=used
        best=max(best,total)
    return 64*(best-64)-b

def compatible(f,j):
    for a in (1,2,3):
        pairs=[(u[i],u[i^a]) for u in (f,j) for i in range(4) if i<(i^a)]
        if max(abs(r-s) for r,s in pairs)>min(r+s for r,s in pairs):
            return False
    return True

def may_coincide(f,j,i,n):
    if f[i]!=f[n]:
        return False
    if i==n:
        return True
    d=max(abs(u[r]-u[r^i^n]) for u in (f,j) for r in range(4))
    return d==0 or (f[i]==2 and d<=2)

@lru_cache(None)
def odd_cost(j,a,r):
    # Options are (credited J weight, lower bound on odd cost).
    choices=[]
    for x in j:
        if x==0:
            extra=m[r-1]//2 if r>=3 else 0
            choices.append([(0,192*a),(256,112*256+192*extra)])
        elif x==1:
            extra=max(3*m[r-1]//4 if r else 0,16 if a>56 else 0)
            choices.append([(128,112*128+192*extra),(256,112*256)])
        else:
            choices.append([(w[x],112*w[x])])
    return min(sum(c for t,c in v) for v in product(*choices) if sum(t for t,c in v)>=256)

def gap(a,b,nonzero):
    d=256-min(a,b)
    q=4*((64*abs(a-b)+d-1)//d)
    if q==0 and not nonzero:
        return 0
    return 32 if q<=32 else max(q,48)

def branches(f,j):
    k=f[1:]
    yield 0,0,[m[t] for t in k]
    for i in (1,2,3):
        if f[i]>=2:
            a=m[f[i]]
            yield a,f[i],[gap(a,m[f[n]],not may_coincide(f,j,i,n)) for n in (1,2,3)]
    for a in [32]+list(range(48,93,4)):
        yield a,0,[gap(a,m[t],True) for t in k]

def main():
    assert tuple(witness(k) for k in R)==m
    rows={}
    for k in combinations_with_replacement(R,3):
        for x in R:
            f=(x,*k)
            for j in product(R,repeat=4):
                if not compatible(f,j):
                    continue
                if budget(k,112*max(256,sum(w[t] for t in j)))<112*w[x]+256:
                    continue
                for a,r,p in branches(f,j):
                    cost=112*w[x]+256+192*(sum(p)+(a if x==0 else 0))
                    slack=budget(k,odd_cost(j,a,r))-cost
                    if slack>=0:
                        key=(''.join(map(str,f)), ''.join(map(str,sorted(j))),a,r,tuple(sorted(p)))
                        rows[key]=max(rows.get(key,0),slack)
    assert len(rows)==23
    for key,value in sorted(rows.items()):
        print(*key,value)
if __name__=='__main__':
    main()
