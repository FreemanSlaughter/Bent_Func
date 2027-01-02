from net import *
from check_high640 import gl
X=np.arange(512)
A=((X&7)==0).astype(int)^((X&56)==0)
p=X>>6&1;q=X>>7&1;t=X>>8
a=wh(1-2*A);b=wh(1-2*(A^(p*q)))
def shapes():
    # Distinct pairs. The first label has no coupling on its radical.
    for f in [0,1,9]:yield 1,0,f,0
    # One pair. Rank of the three-column coupling is at most two.
    for l in [0,1,9]:
        seen=set()
        mats=[(r,s,w)for r in gl for s in gl for w in range(2) if int(r[l&7]+8*s[l>>3])==l and (l!=1 or w==0)]
        for i in range(int(l>0),3):
            for F in H.spaces(6,i):
                V=tuple(span(F))
                if l not in V or V in seen:continue
                for r,s,w in mats:
                    z=[int(r[v&7]+8*s[v>>3])for v in V]
                    if w:z=[((v&7)<<3)+(v>>3) for v in z]
                    seen.add(tuple(sorted(z)))
                f=[z for z in F if z!=l]
                yield 0,l,*((f+[0,0])[:i-int(l>0)]+[0,0])[:2]
def sources():
    for two,l,f,g in shapes():
        cnt=Counter()
        base=A^(p*(t if two else q))^(par(f&X)*(t if two else p))^(par(g&X)*q)^(par(l&X)*t)
        for m in range(512):
            F=base.copy()
            for j in range(3):F^=(par(X & (m>>(3*j)&7))&(X>>(3+j)))&1
            G=None
            h=wh(1-2*F)
            for k in ([i+v for v in (0,256) for i in range(64)] if l else range(64)):
                s=int(h[k])
                if abs(s) not in ([144,112] if two else [144,112,80]):continue
                if G is None:G=wh(1-2*(F^(p*q)))
                if l and k>k^l:continue
                u=np.flatnonzero(abs(G)==208-abs(s))
                if not len(u):continue
                cnt['test']+=len(u)
                j=h[X^k]*np.sign(s)
                z=G[X^u[:,None]]*np.sign(G[u])[:,None]
                valid=(abs(a+b)+abs(z+j))[:,1:].max(1)<=224
                valid&=(abs(a-b)+abs(z-j)).max(1)<=224
                for w in u[valid]:
                    cnt['ok']+=1
                    T=F^par(k&X)^int(s<0)
                    L=F^(p*q)^par(int(w)&X)^int(G[w]<0)
                    yield np.r_[A,A^(p*q),T,L]
        print(two,l,f,g,cnt,flush=True)
if __name__=='__main__':collect('m296',sources(),224)
