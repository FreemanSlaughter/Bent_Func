from collections import Counter
from itertools import product
cap=[0,16,16,24,32,32,38,40,43,48,48]
def theta(n):return max(0,32*(9*n-cap[n]))
def masks(t):
 def xor(it):
    v=0
    for x in it:v^=x
    return v
 # affine map y on three bits up to GL(u), beta normalized to 1
 def gen(i,k,p):
    if i==0:
        yield [p[0]^xor(p[j+1] for j in range(3)if v>>j&1) for v in range(8)];return
    for v in range((1<<k)+(k<4)):
        yield from gen(i-1,k+(v==(1<<k)),p+[v])
 return gen(4,1,[])
def half(t,n):
    # inactive sets 0,1 or 0,1,2,4 on a 3-flat
    S=([0,1] if n==2 else [0,1,2,4]);A=[i for i in range(8)if i not in S]
    for Y in masks(t):
        G=Counter(Y[i]for i in A)
        p=96*(8-n-max(G.values()))
        if t:
            cost=sum(7*([48,32][Y[i]]if Y[i]<2 else 64)for i in S)
            w=cost+32*len(A)+sum(theta(k)for k in G.values())+p
        else:
            cost=sum(7*(16 if not Y[i]else 64)for i in S)
            w=cost+176*len(A)+p
        yield w,tuple(Y),cost,p
def lhs(t,n):
    S=([0,1] if n==2 else [0,1,2,4]);A=[i for i in range(8)if i not in S]
    for w,Y,_,p in half(t,n):
        if w>1900:continue
        for l in masks(t):
            if max(l)>=(4 if t else 8):continue
            if t:
                C=sum(7*(48 if not Y[i]else 32 if Y[i]==1 and l[i]==0 else 64)for i in S)
                G=Counter(Y[i]for i in A)
                val=0
                for y,k in G.items():
                    m=Counter(l[i]for i in A if Y[i]==y)
                    gain=theta(k)+sum(256*n-16*cap[n] for n in m.values())
                    if y==1:gain=max(gain,224*m[0])
                    if y==0:gain=max(gain,80*k)
                    val+=gain+32*k
            else:
                C=sum(7*(64 if Y[i]else 48 if l[i]else 16)for i in S)
                m=Counter((Y[i],l[i])for i in A)
                val=sum(max(176*k,432*k-16*cap[k],(400 if x==(0,0) else 0)*k)for x,k in m.items())
            yield C+val+p,Y,tuple(l),C,val,p
bound={}
for t in (0,1):
    for n in (2,4):
        bound[t,n]=min(row[0]for row in lhs(t,n))
        assert bound[t,n]<1900
assert bound=={(0,2):1504,(0,4):1824,(1,2):1232,(1,4):1632}
assert all(bound[t,2]+bound[s,4]>2672 for t,s in product(range(2),repeat=2))
print('Affine linear labels on a half, minimum F charges',bound)
