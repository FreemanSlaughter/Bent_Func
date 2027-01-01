"""Pure u matrices zero, common direction of dimension at least two."""
from itertools import product
counts=[[],[],[(0,2,2,2),(1,1,1,3)],[(0,0,0,1,1,1,1,2)],[(0,)*10+(1,)*6]]
cap=[0,16,16,24,32,32,38,40,43,48,48]
def theta(n):return max(0,32*(9*n-cap[n]))
for i in range(6,11):
    assert 32*(18*i-2*max(cap[t]+cap[i-t] for t in range(i+1)))>=112*(i-5)
def get(d):
    s=16>>d
    n=1<<d
    possible=[0]+[i for i in range(4,17) if i!=5 and i%s==0]
    good=set()
    for j,m,h in product((s,0),possible,possible):
        if m+j>16:continue
        for z in (s,0):
            if j*z and m!=h or z+h>16:continue
            if not m and h not in [0,8,12,14,15,16]:continue
            if not h and m not in [0,8,12,14,15,16]:continue
            for ns in counts[d]:
                for r in range(n) if z else [-1]:
                    k=ns[r] if z else 0
                    vals=[x for i,x in enumerate(ns) if i!=r]
                    for l in range(sum(vals[:h//s]),sum(vals[-h//s:])+1 if h else 1):
                        a=z-k
                        c=h-l
                        b=10-a-c
                        if b<0:continue
                        room=5808-16*224+112*j-112*m-6*224+112*k-112*l-176*a-32*b
                        penalty=0 if m else 224 if d==3 and j==2 else 448
                        lo=room-112*c-min(96*(b-i)+theta(i)for i in range(b+1))-penalty
                        hi=room-96*(a+b)-112*max(0,c-5)-48*k-max(penalty,48*j)
                        if max(lo,hi)>=0:good.add((d,j,m,z,h,k,l,lo,hi))
    return sorted(good)
rows=sum([get(d)for d in [2,3,4]],[])
for t in rows:print(*t)
assert rows==[(2,4,0,0,8,0,2,-272,32),(2,4,0,4,0,3,0,144,-352),
 (2,4,4,4,4,2,0,48,-240),(2,4,4,4,4,3,1,80,-272),
 (3,2,0,0,8,0,1,-208,160),(3,2,0,0,8,0,2,-272,32),
 (3,2,0,2,0,2,0,80,-272)]
assert min(theta(n)+theta(10-n)+96*min(n,10-n)for n in range(11))>784
from collections import Counter
X=[0,1,2,4,8,15]
Y=sorted(set(range(16))-set(X))
def aff(r):
 return [r[0]^xor(r[i+1]^r[0] for i in range(4)if t>>i&1)for t in range(16)]
def xor(vs):
 x=0
 for v in vs:x^=v
 return x
F=aff([0,0,0,1,2])
assert [F[t]for t in X]==[0,0,0,1,2,3]
def extra(L):
 z=Counter(L[t]for t in Y if F[t])
 return sum(theta(i) for i in z.values())+96*(10-max(z[v]+sum(L[t]==v for t in Y if not F[t])for v in range(4)))
base=min(96*(9-t)+theta(t)for t in range(10))
assert base==608
for r in [1,2]:
 ok=set()
 for c in range(4):
    J=[x^c for x in F]
    w=[x if r==2 else int(x>0)for x in J]
    U=[x if r==2 else int(x>0)for x in F]
    for G in [()]+[g for g in __import__('itertools').combinations([t for t in range(16)if J[t]],4)if not xor(g) and len(set(w[t]for t in g))==1]:
        j=[0 if t in G else w[t]for t in range(16)]
        for a in range(-1,6):
            if a>=0 and not F[X[a]]:continue
            diff=[j[x]^(U[x]if k!=a else 0)for k,x in enumerate(X)]
            if xor(diff):continue
            M=aff(diff);l=[v^b for v,b in zip(M,j)]
            cost=extra(l)+112*(a>=0)-base
            if cost<=144:ok.add((cost,c,G,a,tuple(l)))
 assert not ok
print('Mixed matrix checks complete. See mixed.md for the seven rows.')
