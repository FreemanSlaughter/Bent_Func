from net import *
from functools import cache
X=np.arange(128)
A=((X&7)==0).astype(int)^((X&56)==0)
W=wh(1-2*A)
@cache
def terms(c,m):
 return A ^ (par(X&c)&(X>>6)) ^ reduce(operator.xor,[(par(X & ((m>>(3*j))&7))&(X>>(3+j)))&1 for j in range(3)])
@cache
def build(c,s,p):
    L=[];S=[]
    for m in range(512):
        h=wh(1-2*terms(c,m))
        for k in np.flatnonzero(abs(h)==s):
            w=h[X^k]*np.sign(h[k])
            if np.max((abs(W)+abs(w))[1:])<=p:
                L.append((m,int(k),int(h[k]<0)))
                S.append(w)
    print('forms',c,s,p,len(L),flush=True)
    return L,np.array(S,dtype=np.int16)
def word(c,r):
 m,k,s=r
 return terms(c,m)^par(X&k)^s
def run():
 U,F=build(9,32,40)
 for c in [9,10,18]:
    V,G=build(c,32,48)
    def cross(k,b):
        return sum(1<<(i+3*j) for i in range(3)for j in range(3) if (k>>i&b>>(3+j)^k>>(3+j)&b>>i)&1)
    D={}
    for i in range(6):
        t=cross(9,1<<i) | (cross(c,1<<i)<<9)
        while t:
            k=t.bit_length()
            if k in D:t^=D[k]
            else:D[k]=t;break
    mask=sum(1<<(i-1)for i in D)
    M,H=build(c^9,24,48)
    if not M:continue
    ids=[[]for _ in range(512)]
    for i,t in enumerate(M):ids[t[0]].append(i)
    lim=max(map(len,ids))
    z=np.array([r+[-1]*(lim-len(r)) for r in ids])
    r=np.array([t[0]for t in V])
    count=passed=0
    for i,(a,f) in enumerate(zip(U,F)):
        p,q=np.where(z[a[0]^r]>=0)
        ok=(mask&(a[0]+(r[p]<<9)))==0
        p,q=p[ok],q[ok]
        if not len(p):continue
        j=z[a[0]^r[p],q]
        count+=len(p)
        v,w=G[p],H[j]
        ok=((abs(W+f)+abs(v+w))[:,1:].max(1)<=48)&((abs(W-f)+abs(v-w)).max(1)<=48)
        for u in np.flatnonzero(ok):
            passed+=1
            yield np.r_[A,word(9,a),word(c,V[p[u]]),word(c^9,M[j[u]])]
    print('slope',c,count,passed,flush=True)
if __name__=='__main__':collect('edge304',run(),192)
