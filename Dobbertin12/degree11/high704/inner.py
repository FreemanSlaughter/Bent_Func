from net import *
from check_high640 import gl
from collections import Counter
def sample():
 X=np.arange(128);x=X&7;y=(X>>3)&7
 V=((x==0)^(y==0)).astype(int) ^ ((X>>6)&(par(x&y)^1))
 W=abs(wh(1-2*V))
 GG=[]
 for g in gl:
    Y=next(a for a in gl if np.all(par(g[x]&a[y])==par(x&y)))
    GG.extend([g[x]+8*Y[y]+(X&64),g[y]+8*Y[x]+(X&64)])
    assert (V[GG[-1]]==V).all() and (V[GG[-2]]==V).all()
 for l in [0,1,2]:
    seen=set()
    for B in H.spaces(7,l):
        s=tuple(span(B))
        if s in seen or any(W[i]>8 for i in s[1:]):continue
        for g in GG:
            seen.add(tuple(sorted(int(wh(1-2*par(i&g)).argmax())for i in s)))
        yield V,W,B
def reduced(B):
 # Coordinates x_i y_j, u x_i, u y_i. Kill internal pairs by translation.
 X=np.arange(128);x=X&7;y=(X>>3)&7
 terms=[(1<<j)|(8<<i) for i in range(3)for j in range(3)]+[64|(1<<j) for j in range(6)]
 V=((x==0)^(y==0)).astype(int) ^ ((X>>6)&(par(x&y)^1))
 M=[anf(V^V[X^j])for j in [1<<i for i in range(7)]]
 M+=[anf(par(X&b)&(X>>j))for b in B for j in range(7)]
 v=terms+ [k for k in range(128) if k.bit_count()==2 and k not in terms]
 assert len(v)==21
 D={}
 for row in M:
    t=sum(1<<i for i,a in enumerate(v)if a in row)
    while t:
        p=t.bit_length()-1
        if p not in D:D[p]=t;break
        t^=D[p]
 assert all(i in D for i in range(15,21))
 return [a for i,a in enumerate(v)if i not in D]
def inner():
 X=np.arange(128)
 for V,W,B in sample():
    l=len(B)
    R=reduced(B)
    M=span(B)
    J=1-2*par(np.arange(1<<l)[:,None]&np.arange(1<<l))
    ids=X[None,:]^np.array(M)[:,None]
    cnt=Counter()
    for m in range(1<<len(R)):
        F=V.copy()
        for j,z in enumerate(R):
            if m>>j&1:F^=(X&z)==z
        H0=wh(1-2*F)
        for i in range(1<<l):
            G=(J[i]@H0[ids])
            for k in range((3-l)//2+1):
                # pure sign contribution 2^(3-l-k)
                for u in np.flatnonzero(abs(G)==24<<(l+k)):
                    if any(u^b<u for b in M):continue
                    z=G[X^u]
                    if max((abs(z)+W*(1<<(l+k)))[1:])>32<<(l+k):continue
                    Y=np.concatenate([F^par(X&int(u^t))^int(G[u]<0)^((i&h).bit_count()%2) for h,t in enumerate(M)])
                    U=np.tile(V,1<<(l+2*k))
                    T=np.r_[U,Y,Y,Y,Y^1] if k else np.r_[U,Y]
                    if max(abs(wh(1-2*T)[1:]))>len(T)//8:continue
                    cnt[k]+=1
                    yield T
    print('couplings',B,len(R),cnt,flush=True)
if __name__=='__main__':collect('inner',inner())
