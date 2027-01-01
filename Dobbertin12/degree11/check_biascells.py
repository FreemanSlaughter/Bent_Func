"""Check small integer bounds. See biascells.md."""
from check_bal10 import arrays, verify, product, wh
import numpy as np
from math import comb
from pathlib import Path
import json

def model(opt):
    st=[]
    for e in range(4):
        M=int(e!=3)
        for t in [0,1]:
            for a,b in product(range(-16-2*t,17+2*t,4),repeat=2):
                if (a-b)//4%2!=M:continue
                A=(a//4)%2
                D=((a-b-4*M)//8)%2
                st.append(dict(e=e,M=M,t=t,A=A,D=D,s=a+b,d=a-b,z=int(a==0 or b==0)))
        L=int(e==3)
        for j in range(9):
            Q=(j+1)//2%2
            B=int(j<=2 or j>=7)^(L*Q)
            for a,b in product(range(-15+4*B,18,8),range(-15+4*(B^L),18,8)):
                D=((a-b-4*L)//8)%2
                st.append(dict(e=e,Z=1,M=L,A=B,D=D,Q=Q,j=j,s=a+b,d=a-b))
    y=arrays(st)
    t,e,A,M,D,Z=y['t'],y['e'],y['A'],y['M'],y['D'],y['Z']
    X=1-Z
    sn=1-2*(e==3)
    R=[]
    def add(a,b):R.append((a,b))
    def eq(a,b):add(a,b);add(-a,-b)
    def bound(a,b):add(a,b);add(-a,b)
    for x in [y['s'],y['d']]:
        eq(x*x,1024**2)
        bound(x*Z,1024*32)
        bound(x*Z*sn,1024*16)
        for i in range(4):
            ch=1-2*((e&i&1)^((e&i)>>1))
            bound(x*X*ch,1024);bound(x*X*ch*sn,2048)
            bound(x*Z*ch*(1-2*y['Q']),2048);bound(x*Z*ch*sn*(1-2*y['Q']),1024)
        add(32*x*Z+X*x**2,1024**2)
        for f in [lambda j:8-2*j,lambda j: (-1)**j]:
            v=f(y['j'])*(1-2*y['Q'])
            k=f(0)
            for i in range(4):
                ch=1-2*((e&i&1)^((e&i)>>1))
                bound(x*Z*v*ch,2048*k);bound(x*Z*v*ch*sn,1024*k)
    for i in range(4):
        for j in range(9):
            eq(Z*(e==i)*(y['j']==j),comb(8,j))
        xi=X*(e==i);zi=Z*(e==i)
        eq(xi,256);eq(t*xi,120+16*opt[i])
        for a in [A,A^D]:
            for xx in [xi,zi]:
                add(-xx*a,-46);add(xx*a,210)
            for h in [t,1-t]:
                add(-xi*a*h,-10)
    add(-y['z'],-1)
    dx=D*(1-M)*X
    dz=D*(1-M)*Z
    k=(1-M)*(X-t)*A
    w=(A^D)*t*M
    def row(v,*assumptions):
        return R+[(-a,-b) for a,b in assumptions],v,Z,[1024,1024]
    yield row(dz),96
    yield row(dx,(dz,64)),64
    yield row(k+w,(dz,64)),(68 if opt==[1,1,1,0] else 60)
    yield row(dx),96
    yield row(w,(dx,64)),(60 if opt==[1,1,1,0] else 56)

def rows():
    for i in [1,3]:
        for j in [0,1]:
            yield from model([1]*(i-j)+[0]*(3-i+j)+[j])

if __name__=='__main__':
    check=json.loads(Path(__file__).with_name('biascells.json').read_text())
    records=list(rows())
    assert len(check)==len(records)
    for (data,lim),cert in zip(records,check):
        u=verify(data,cert)
        assert u<lim*cert[0]
        print('upper bound',u//cert[0] if u>=0 else 'infeasible','required below',lim)

    # The G values and the two transforms in the small remainder proof.
    u=np.arange(1024)
    k=np.array([int(i%256).bit_count() for i in u])
    L=(u>=768).astype(int)
    r=1-2*((k//2%2)^L^1)
    r0=1-2*(((k+1)//2%2)^L)
    a=r0*(5-k-k%2-2*L)
    b=r0*(5-k-k%2+2*L)
    s=wh(r)//32
    assert np.all(abs(s)==1)
    assert np.sum((a==-3)&(L==0))==135
    assert np.max(s*wh(r*(a==-3)*(L==0)))==15
    E=(a==5)|(b==5)
    assert np.sum(E&(L==0))==3 and np.sum(E& (L==1))==45
    f=s*wh(r*E)
    i=8-k
    h=(i<=1)|(i==8)
    j=(i==4)|(i==5)
    assert np.all(f==np.where(u<256,np.where(h,30,np.where(j,-2,-6)),np.where(h,-26,np.where(j,6,2))))
    assert np.sum(b==-7)==1
    B=np.tile(((a[768:]-1)//4)%2,4)
    H=abs(wh(B)[:256]//4)
    large=set(np.flatnonzero(H==34))
    assert H[0]==94 and len(large)==9 and all(x^y not in large for x in large for y in large)
    assert max(v for v in H[1:] if v<34)<=6
    print('Low-remainder sign and intersection checks passed')
