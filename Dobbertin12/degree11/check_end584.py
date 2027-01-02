"""Exact balanced rank-pair (2,3) exclusions. See end584.md."""
from collections import Counter
from pathlib import Path
import json
import sys
import numpy as np
from check_bal23_584v import data, kernel, polar, span_basis, model
from check_bal10 import verify


def co(k):
    B,r,d,L,label,forms,bound=data(k)
    PL=polar(L)
    U=span_basis(kernel(PL))
    K=kernel([a^b for a,b in zip(PL,polar((r<0).astype(int)))])
    p=[next(t for t in K if label[t]==e) for e in range(16)]
    y=np.array([np.bitwise_xor.reduce([0]+[u for j,u in enumerate(U) if i>>j&1]) for i in range(64)])
    x=np.array(p)[:,None]^y[None,:]
    assert np.all(label[x]==np.arange(16)[:,None])
    assert len(np.unique(x))==1024
    for a in range(16):
        for b in range(16):
            assert p[a]^p[b]==p[a^b]
    return x,B[x],(r[x]<0).astype(int),d[x],L[p], ((r*(1-4*B)-d)//8%2)[x]


def specs(k):
    rows,Y,value=model(k)
    Z,M,D,G,pi,c,l,u,v,e=[Y[x] for x in ('Z','M','D','G','pi','c','l','u','v','e')]
    X=1-Z
    P=Y['P']*X
    H=Y['P']*Z
    N=((v-2+4*M)//16%2)*(X-P)
    V=(((c+l)//2-G)//8%2)*Z
    out=V*(1-D)
    bad=out*(2-M)+((c-l-2)//16%2)*D*Z*M
    rows=rows+[(P,64),(H*(1-M),0),(-P*(e==0),-64)]
    def trial(name,obj,limit,extra=()):
        return name,(rows+list(extra),obj,Z,[1024,1024]),limit
    yield trial('N outside P',N,32)
    rows.append((N,0))
    switch=P*((v*(1-2*M)+6)//16%2)
    yield trial('N inside P',switch,64)
    rows.append((switch,0))
    yield trial('bad',bad,22)
    yield trial('V',V,166)
    xx,B,q,d,L,E=co(k)
    Y0=np.arange(64)
    for j in range(k-1):
        # Representatives, up to exchanging triples in II. In III try all three axes.
        for f in ([1,2] if k==2 else ([0,1,2] if j else [0])):
            S=np.zeros(64,int)
            if k==2:
                he=(np.arange(16)>>2>0).astype(int)^(f==2)
                slope=f
            else:
                he=(np.arange(16)==0).astype(int)
                slope=1
                if j:S[(Y0 & (63^(3<<(2*f))))==0]=1
            t=q^((np.bitwise_count(Y0&slope).astype(int)&1)^he[:,None])
            K=(1-2*q)*d
            U=(1-2*t)*L[:,None]
            extra=[]
            def eq(a,b):
                extra.extend([(a,b),(-a,-b)])
            cnt=Counter((a,b,g,l1,vv) for a in range(16) for b,g,l1,vv in zip(B[a],K[a],U[a],S))
            for key,num in sorted(cnt.items()):
                a,b,g,l1,vv=key
                eq(Z*(e==a)*(D==b)*(G==g)*(V==vv)*(M*(1-2*H)==l1),num)
            for sgn in (-1,1):
                for R,cap in ((M*(1-2*H),1536),(G,(k+4)*1024)):
                    for fn in (c,l):
                        extra.append((sgn*fn*R,cap))
            if k==2 or j:
                yield trial('exclude template %d/%d'%(j,f),X*0,0,extra)
                continue
            po=pi*(1-P)
            yield trial('pi outside',po,8,extra)
            yield trial('negative D at seven',-D*X,-440,extra+[(-po,-7)])
            yield trial('negative D at zero',-D*X,-250,extra+[(po,0)])
            for a,limit in [(20,352),(28,368)]:
                eq(X*D,14*a+64)
                eq(P*D,64-a)
                yield trial('negative sign sum at %d'%a,-(1-2*D)*(1-2*M)*v,-56*limit,
                            extra+[(po,0),(-pi*P,-8)])
                del extra[-4:]


def generate(spec,limit):
    # No floating point enters verification. Used only to obtain candidate multipliers.
    import scipy.optimize as so
    import scipy.sparse as sp
    rows,obj,Z,_=spec
    A,B=zip(*rows)
    A=np.asarray(A,dtype=float)
    if limit==0:
        A=np.column_stack([A,-np.ones(len(A))])
        obj=np.r_[obj,-1.]
    opt=so.linprog(-1.*obj,sp.csc_matrix(A),B,options={'threads':1})
    assert opt.success, opt.message
    scale=10000000
    cert=[scale,[[i,int(round(x*scale))] for i,x in enumerate(-opt.ineqlin.marginals) if x*scale>0.5]]
    return cert


def main():
    path=Path(__file__).with_name('end584.json')
    building='--generate' in sys.argv
    certs=[] if building else json.loads(path.read_text())
    i=0
    for k in (2,3):
        for name,spec,limit in specs(k):
            if building:
                certs.append(generate(spec,limit))
                path.write_text(json.dumps(certs,separators=(',',':'))+'\n')
            cert=certs[i]
            i+=1
            v=verify(spec,cert)
            print(k,name,v,'<',limit*cert[0],flush=True)
            assert v<limit*cert[0]
    assert i==len(certs)



def small_inputs(path):
    import subprocess
    words=[]
    powers=np.uint64(1)<<np.arange(64,dtype=np.uint64)
    def put(a):
        words.append(str(int(powers[a==1].sum())))
    for k in (2,3):
        x,B,q,d,L,E=co(k)
        A=B[5]
        put(A)
        Y=np.arange(64)
        if k==2:
            assert np.array_equal(L,np.array([int(bool(i&3)^bool(i>>2)) for i in range(16)]))
            groups=[[1,2,3],[4,8,12]]
        else:
            groups=[[0],[1,2,4,8,15]]
        assert sorted(sum(groups,[]))==np.flatnonzero(L).tolist()
        for e in np.flatnonzero(1-L):
            if k==3 or e: assert np.array_equal(B[e],A)
            else: assert B[e].sum()==28
        for f in range(64):
            for group in groups:
                for h in (0,1):
                    U=[]
                    for e in group:
                        t=q[e]^((np.bitwise_count(Y&f).astype(int)&1)^h)
                        U.append(B[e]*(((1-2*q[e])*d[e]-1-4*(1-2*t))//8%2))
                    assert all(np.array_equal(a,U[0]) for a in U)
                    put(U[0])
        # Quadratic-or-lower restrictions vanishing on the regular labels.
        mon=[a for a in range(16) if a.bit_count()<=2]
        V=np.array([((np.arange(16)&a)==a).astype(int) for a in mon])
        W=((np.arange(2048)[:,None]>>np.arange(11)&1)@V)%2
        keep=[e for e in range(16) if not L[e] and (e or k==3)]
        W=W[~W[:,keep].any(1)]
        assert len(W)==(4 if k==2 else 2)
        for group in groups:
            assert np.all(W[:,group]==W[:,group[:1]])
        if k==3:
            assert np.all(W[:,0]==W[:,1])
            Q=q[0]^(Y&1)
            assert np.all(B==A^(L[:,None]*Q)^(np.arange(16)==0)[:,None])
            assert np.all(E==(Y==0)^A*((np.arange(16)==0)[:,None]^L[:,None]*(1^Q)))
            assert np.all(q==q[0]^(1-L[:,None]))
            assert np.all(Q==((Y&2>0).astype(int)^(Y&3==3).astype(int)^
                              (Y&12!=0).astype(int)^(Y&48!=0).astype(int)))
            put(A)
            put(Q)
    subprocess.run([path],input=' '.join(words)+'\n',text=True,check=True)


if __name__=='__main__':
    main()
    if '--generate' not in sys.argv:
        small_inputs(sys.argv[1])
