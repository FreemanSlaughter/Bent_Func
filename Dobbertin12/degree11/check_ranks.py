"""Redundant numerical checks for the analytic rank-six proof and general bounds."""
from itertools import combinations, product
from fractions import Fraction as Q

def span(rows):
    a = [0]
    for row in rows:
        a.extend([row ^ b for b in a])
    return a

def cube(d):
    x = [sum(1<<v for v in range(1<<d) if v>>i&1) for i in range(d)]
    return (1<<(1<<d))-1,x,span([u&v for u,v in combinations(x,2)])

u,x,quad = cube(6)
t = (x[0]&x[1]) ^ (x[2]&x[3]) ^ (x[4]&x[5])
t0 = u^t
aff = span(x+[u])
assert t0.bit_count()==36
assert min((t0&v).bit_count() for v in aff[1:])==16
seen=0
for q in quad:
    vals=[q^a for a in aff]
    mn = min(v.bit_count() for v in vals)
    mn0 = min((v&t0).bit_count() for v in vals)
    assert mn in (0,16,24,28)
    if mn==16:
        assert mn0>=6
        # A zero contraction with the inverse symplectic form.
        if sum((q>>m)&1 for m in (3,12,48))%2==0:
            assert mn0>=8
    if mn==24:
        assert mn0>=6
    assert all((v&t0).bit_count()>=6 or v in (0,t) for v in vals)
    seen += len(vals)
assert seen==2**22
print("Rank-six index inequalities checked for",seen,"quadratics including affine terms.")
for a,b in combinations(aff[1:64],2):
    counts=sorted((t0&j&k).bit_count() for j in (a,a^u) for k in (b,b^u))
    assert counts in ([8,8,8,12],[6,10,10,10])
u,x,quad=cube(5)
aff=span(x+[u])
t=(x[0]&x[1])^(x[2]&x[3])
assert min((v&(u^t)).bit_count() for v in aff[1:])==8
assert min((v&(u^t^x[4])).bit_count() for v in aff[1:])==6
assert all(((a^q)&(u^t)).bit_count()>=2 or (a^q) in (0,t) for q in quad for a in aff)
cost=(0,Q(1,4),Q(3,8))
pairs=set()
for j,k,f,g in product(range(3),repeat=4):
    if (j==k==0 or f==g==0 or max(abs(j-k),abs(f-g))>min(j+k,f+g)):
        continue
    s=32*(cost[j]+cost[k])+2*((j==0)+(k==0))+20*cost[f]+16*cost[g]
    if s<21:
        pairs.add((tuple(sorted((2*j,2*k))),tuple(sorted((2*f,2*g)))))
assert pairs=={((0,2),(0,2)),((0,2),(2,2)),((2,2),(0,2)),((0,4),(0,4))}
for n,e,s in [(7,4,Q(37,2)),(7,6,18),(7,0,19),(5,0,20),(4,0,18),
              (3,0,Q(27,2)),(1,0,11)]:
    margin=Q(7,4)*s+Q(1,8)-Q(21,4)-Q(e,8)
    assert margin>0 and margin**2>4*n*(28-e)
print("Rank-six parallel sections, four matrix cases and Fourier comparisons verified.")
for k,h,expected in [(2,0,[672,828]),(3,32,[712,792]),(4,80,[772,812,852]),(5,132,[976,992,1008])]:
    indices=range(-1 if k>=4 else 0,2)
    uppers=[]
    for i in indices:
        wt=1024+i*(1024>>k)
        u=(68*wt+2048*(2**k-1)-256-112*h)//112
        if k==5:
            u=min(u,(28*(68*wt-2048-256-112*h)+2048*1020)//(28*128))
        uppers.append(4*(u//4))
    assert uppers==expected
assert (52*2048-256)//112==948 and (948-160)//8*8==784
print("All upper endpoint comparisons verified.")
