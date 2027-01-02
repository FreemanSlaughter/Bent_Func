"""High sections at weight 728. See high728.md."""
import sys
from itertools import combinations_with_replacement, permutations
from collections import Counter
import numpy as np
from check_high712 import cuts, sums
from check_high640 import gl, span, anf, wh, par
import check_high640 as H
import check_nine648 as cut

if not __debug__:
    raise RuntimeError('Assertions required')


def check_sections():
    rows=list(cuts(728))
    print('High cuts',rows)
    assert len(rows)==26
    for m,r,t in rows:
        if r==112:
            total=2*m-432
            peak=1456-4*m
            h=736-2*m
            print('label sums',m,sums(cut.T9,total,peak-288+h))
        if t==32:
            h=512-2*(m-r)
            pairs=sums(cut.sums_delta(5),h,2*m-4*r-128)
            assert len(pairs)==1
            a,b=pairs[0]
            u=abs(cut.wh(np.array([192,64,a,b]))[1:])
            w=1024-2*(728-m)
            opts=[]
            for x in combinations_with_replacement(sorted(cut.sums_delta(5)),4):
                if sum(x)!=w:continue
                if any((u+abs(cut.wh(y)[1:])).max()<=1456-4*m for y in permutations(x)):
                    opts.append(x)
            print('triple',m,pairs,opts)
    # With sum 112 the second section at m=312 reduces to a six-bit
    # correction of sum 28. Internal pairs have been cleared by translations.
    Y=np.arange(64)
    found=0
    for m in range(512):
        w=cut.G6.copy()
        for j in range(3):
            w^=(par(Y&(m>>(3*j)&7))&(Y>>(3+j)))&1
        h=wh(1-2*w)
        picks=np.flatnonzero(abs(h)==28)
        if not len(picks):continue
        assert len(picks)==1
        assert m in {i|(j<<3)|(k<<6) for i in range(8) for j in range(8) for k in range(8)
        if len({0,i,j,k})==2}
        found+=1
    assert found==49
    assert 20 not in cut.sums_delta(2)
    print('Rank-one cross matrices',found)


def sample():
    X=np.arange(128);x=X&7;y=(X>>3)&7
    V=((x==0)^(y==0)).astype(int) ^ ((X>>6)&(par(x&y)^1))
    W=abs(wh(1-2*V))
    GG=[]
    for g in gl:
        Y=next(a for a in gl if np.all(par(g[x]&a[y])==par(x&y)))
        GG.extend([g[x]+8*Y[y]+(X&64),g[y]+8*Y[x]+(X&64)])
        assert (V[GG[-1]]==V).all() and (V[GG[-2]]==V).all()
    for l in [1]:
        seen=set()
        for B in H.spaces(7,l):
            s=tuple(span(B))
            if s in seen or any(W[i]>20 for i in s[1:]):continue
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
                for k in [1]:
                    # pure sign contribution 2^(3-l-k)
                    for u in np.flatnonzero(abs(G)==18<<(l+k)):
                        if any(u^b<u for b in M):continue
                        z=G[X^u]
                        if max((abs(z)+W*(1<<(l+k)))[1:])>38<<(l+k):continue
                        Y=np.concatenate([F^par(X&int(u^t))^int(G[u]<0)^((i&h).bit_count()%2) for h,t in enumerate(M)])
                        U=np.tile(V,1<<(l+2*k))
                        T=np.r_[U,Y,Y,Y,Y^1] if k else np.r_[U,Y]
                        if max(abs(wh(1-2*T)[1:]))>304:continue
                        cnt[k]+=1
                        yield T
        print('couplings',B,len(R),cnt,flush=True)


def at288():
    with open('m288.in','w') as out:
        for v in inner():
            assert v.sum()==728 and abs(wh(1-2*v)[1:]).max()==304
            print(11,*anf(v),file=out)


X=np.arange(512)
A=((X&7)==0).astype(int)^((X&56)==0)
p=X>>6&1;q=X>>7&1;t=X>>8


def at_pair(m):
    total=2*m-432
    peak=1456-4*m
    R=p*q
    if m==312:
        R=R^((X&1)&(X>>3&1))
        h=wh(1-2*(A^R))
        u=np.flatnonzero(abs(h)==112)
        print('U options',u)
        R^=par(X&u[0])^int(h[u[0]]<0)
        assert u[0]<64
    a=wh(1-2*A);b=wh(1-2*(A^R))
    assert a[0]+b[0]==1024-2*m
    seen=set()
    out=open('m%d.in'%m,'w')
    for two in (0,1):
        for l in ([0,1,9] if m==296 else [0,1,2,9,10,18]):
            if not two and l==0:continue
            cnt=Counter()
            group=[0,1,2] if m==296 else [0,1,2,3,4]
            for f in (r+s*8 for r in group for s in group):
                # for one pair with 96 coupled first and 64 unpaired s, include rank three
                gs=[0]
                if not two and m==296 and l==1:gs=[r+8*s for r in [0,1,2,3,4]for s in [0,1,2]]
                for g in gs:
                    base=A^(p*(t if two else q))^(par(f&X)*(t if two else p))^(par(l&X)*(q if two else t))^(par(g&X)*q)
                    for j in range(512):
                        F=base.copy()
                        for i in range(3):F^=(par(X & (j>>(3*i)&7))&(X>>(3+i)))&1
                        h=wh(1-2*F)
                        kbits=np.arange(64)
                        if l:kbits=np.r_[kbits,kbits+(128 if two else 256)]
                        opts=([144,112,96,80] if two else [32,64,96])
                        ks=kbits[np.isin(abs(h[kbits]),opts)]
                        if len(ks)==0:continue
                        G=wh(1-2*(F^R))
                        for k in ks:
                            s=int(h[k])
                            if l and k>k^l:continue
                            u=np.flatnonzero(abs(G)==total-abs(s))
                            if not len(u):continue
                            cnt['test']+=len(u)
                            j=h[X^k]*np.sign(s)
                            z=G[X^u[:,None]]*np.sign(G[u])[:,None]
                            valid=(abs(a+b)+abs(z+j))[:,1:].max(1)<=peak
                            valid&=(abs(a-b)+abs(z-j)).max(1)<=peak
                            for w in u[valid]:
                                cnt['ok']+=1
                                T=F^par(k&X)^int(s<0)
                                L=F^R^par(int(w)&X)^int(G[w]<0)
                                V=np.r_[A,A^R,T,L]
                                if V.tobytes() in seen:continue
                                assert V.sum()==728 and abs(wh(1-2*V)[1:]).max()==peak
                                seen.add(V.tobytes());print(11,*anf(V),file=out)
            print(m,two,l,cnt,flush=True)
    print('total',len(seen))
    out.close()


def at304():
    X=np.arange(128);A=cut.G6
    A=np.r_[A,A]
    a=wh(1-2*A)
    def cores(s,t,peak):
        G=[]
        for m in range(512):
            F=A.copy()
            for j in range(3): F^=(par(X & (m>>(3*j)&7))&(X>>(3+j)))&1
            F^=(X>>6)*par(X&s)
            h=wh(1-2*F)
            for k in np.flatnonzero(abs(h)==t):
                if s and k>k^s:continue
                if not s and k>=64:continue
                if (abs(h[X^k])*(2 if s==9 else 1)+2*abs(a))[1:].max()<=peak:G.append((m,int(k),int(h[k]<0),F^par(k&X)^int(h[k]<0),h[X^k]*np.sign(h[k])))
        print('cores',s,t,peak,len(G),flush=True)
        return G
    def main():
        out=open("m304.in","w")
        U=cores(9,32,80)
        for l in [0,1,2]:
            V=cores(l,56 if l==0 else 48,120)
            n=t=0
            for _,_,_,f,h in U:
                for _,_,_,g,v in V:
                    B=A^f^g
                    H=wh(1-2*B)
                    for i in np.flatnonzero(abs(H)==(32 if l==0 else 40)):
                        t+=1
                        w=H[X^i]*np.sign(H[i])
                        if np.max((2*abs(a+h)+abs(v+w))[1:])>120 or np.max(2*abs(a-h)+abs(v-w))>120:continue
                        c=B^par(X&i)^int(H[i]<0)
                        T=np.r_[np.tile(A,4),np.tile(f,4),g,g,g,g^1,c,c,c,c^1]
                        if max(abs(wh(1-2*T)[1:]))>240:continue
                        assert T.sum()==728
                        n+=1
                        print(11,*anf(T),file=out)
            print('count',l,t,n,flush=True)
    main()


if __name__=='__main__':
    for test in (['cuts','288','296','304','312'] if len(sys.argv)<2 else sys.argv[1:]):
        if test=='cuts':check_sections()
        elif test=='288':at288()
        elif test in ('296','312'):at_pair(int(test))
        elif test=='304':at304()
        else:raise ValueError(test)
