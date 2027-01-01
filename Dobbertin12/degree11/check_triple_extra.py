"""Affine perturbations on the rank-four index set, with one internal triple."""
from itertools import combinations, permutations
from collections import Counter

inactive=(0,1,2,4,8,15)
active=tuple(i for i in range(16)if i not in inactive)

def span(b):
    out=[0]
    for u in b:out+=[v^u for v in out]
    return out

def planes():
    images=[]
    for p in permutations(inactive):
        L=span([p[0]^j for j in p[1:5]])
        a=tuple(v^p[0] for v in L)
        assert len(set(a))==16 and tuple(a[j]for j in inactive)==p
        images.append(a)
    seen=set()
    for a,b,c,d in combinations(range(16),4):
        if a^b^c^d:continue
        P=(a,b,c,d)
        if P in seen:continue
        seen.update(tuple(sorted(g[i]for i in P))for g in images)
        yield P
    assert len(seen)==140

def shifts(d,k,pre=()):
    if len(pre)==5:
        yield tuple(v^pre[0]for v in span(pre[1:]))
    else:
        for z in range((1<<k)+(k<d)):
            yield from shifts(d,k+(z==1<<k),pre+(z,))

def run():
    count=0
    for P in [()]+list(planes()):
        for e in ([0] if not P else [1,2]):
            budget=1232 if not P else 1008
            for x in shifts(4,max(e,1)):
                y=[v^(e if j in P else 0)for j,v in enumerate(x)]
                n=Counter(y[i]for i in inactive)
                a=Counter(y[i]for i in active)
                cost=224*(6-n[0])-112*n[1]+96*(10-max(a.values()))+80*a[1]
                if cost>budget:continue
                if len({v>>1 for v in a})<3:continue
                if max(a.values())>4:cost+=96
                assert cost>budget,(P,e,x,a,cost)
        if not P:continue
        for x in shifts(2,1):
            y=[v^(j in P) for j,v in enumerate(x)]
            n=Counter(y[i]for i in inactive)
            a=Counter(y[i]for i in active)
            cost=168*(6-n[0])+56*(10-max(a.values()))
            if cost>432:continue
            assert 432-cost<=208 and max(a.values())>=6
            assert n[0]-(432-cost)//112>=5
            count+=1
    print('Single-triple plane check passed, residual paired patterns',count)
if __name__=='__main__':run()
