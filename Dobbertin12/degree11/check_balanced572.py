"""Integer checks for balanced T at auxiliary weight 572. See balanced572.md."""
from check_bal10 import arrays, product, verify, definitions
from pathlib import Path
import json
import numpy as np
def model(t):
    st=[]
    B0,r,d,E=definitions(464)
    x=np.arange(1024);x=(x&1)|((1^(x>>1)^(x>>2)^(x>>3))&1)<<1;names=[]
    for e in range(4):
        M=int(e==t)
        for A in [0,1]:
            for a,i in product(range(-18,19,4),range(-16,17,4)):
                if (a-2+4*(A^M))%8 or (i-4*A)%8:continue
                u,v=a-i,a+i
                P=((v-2+4*M)//8)%2
                st.append(dict(e=e,vv=((v-2+4*M)//16)%2,pi=((a-2+4*(A^M))//8)%2,D=A,P=P,DP=A^P,u=u,v=v,s=u*u,b=v*v,origin=int(i==0)))
        L=int(e==3)
        for B,G in sorted(set(zip(B0[x%4==e],(r*d)[x%4==e]))):
            names.append((e,B,G))
            for a,b in product(range(-15+4*B,18,8),range(-15+4*(L^B),18,8)):
                c,l=a+b,a-b
                P=((l-4*L)//8)%2
                V=(a-G)//8%2
                st.append(dict(Z=1,e=e,ll=(l//16)%2,D=B,G=G,V=V,dtest=G*c,P=P,DP=B^P,c=c,l=l,s=c*c,b=l*l,os=c*c,ot=l*l))
    y=arrays(st)
    rows=[]
    def add(a,b):rows.append((a,int(b)))
    def eq(a,b):add(a,b);add(-a,-b)
    eq(y['s'],1024**2);eq(y['b'],1024**2)
    for s in (-1,1):
        add(s*y['v'],1024)
        add(y['c']+s*y['u'],32768)
        add(s*32*y['u']+y['os'],1024**2)
    add(32*y['c']-y['os'],0);add(-y['origin'],-1)
    for e in range(4):
        for n in [0,1]:
            x=(y['e']==e)&(y['Z']==n)
            eq(x.astype(int),256)
            for d in ['D','DP']:
                add(-y[d]*x,-46);add(y[d]*x,210)

    for i in range(4):
        a,b=(i&1),(i>>1)
        ch=(-1)**(((y['e']&1)*a+(y['e']>>1)*b)%2)
        for j in [-1,1]:
            add(j*ch*y['v'],1024)
            add(j*ch*(1-2*(y['e']==3))*y['v'],2048)

    B0,r,d,E=definitions(464);x=np.arange(1024);x=(x&1)|((1^(x>>1)^(x>>2)^(x>>3))&1)<<1
    for e,B,G in names:
        eq(y['Z']*(y['e']==e)*(y['D']==B)*(y['G']==G),np.count_nonzero((x%4==e)&(B0==B)&(r*d==G)))
    for sg in [-1,1]:add(sg*y['dtest'],6144)
    return y,rows

from check_bal10 import wh
from check_sparse16 import mob
from collections import Counter

x=np.arange(1024)
B,r,d,E=definitions(464)
e=(x&1)|((1^(x>>1)^(x>>2)^(x>>3))&1)<<1
cs={}
for i in range(2048):
    h=(r<0)^(np.bitwise_count(i&x).astype(int)%2)^(i>>10)
    key=tuple(int(np.sum(h*((e==3)&(r*d==G)))) for G in (1,-3,5))
    cs.setdefault(key,[]).append(i)
last=(56,64,0)
assert len(cs)==14 and cs[last]==[0,14,1025,1039]

def trials(t):
    y,R=model(t)
    g=y['Z']
    def problem(o,rows=None):
        return (list(R) if rows is None else rows),o,g,[1024,1024]
    P=y['P']*(1-g)
    H0=y['P']*g
    S=(y['e']==3)*1
    H=H0*(1-S)
    D=y['D']*(1-g)
    N=y['vv']
    pi=y['pi']
    V=y['V']
    yield 'P',problem(P),128
    R.append((P,0))
    yield 'H outside',problem(H),128
    R.append((H,0))
    yield 'N',problem(N),64
    R.append((N,0))
    yield 'V outside',problem(V*(1-S)),90
    for s in (-1,1):
        R.append((s*y['l']*y['G'],6144))
        for a in ['c','l']:
            R.append((s*(1-2*H0)*S*y[a],1024))
    for key in sorted(cs):
        rr=list(R)
        for f,v in zip([1,-3,5],key):
            u=H0*(y['G']==f)
            rr.extend([(u,v),(-u,-v)])
        for flag in [0,1]:
            rows=rr+([(-V,-64)] if flag else [(V,0)])
            tag=str(key)+' V'+(' positive' if flag else ' zero')
            yield tag+' pi',problem(pi,rows),10 if flag else 22
            exceptional=not flag and key==last
            yield tag+' joint',problem(22*pi-D,rows),1 if exceptional else -64
            if exceptional:
                correction=g*(((1-2*H0)*y['l']-4*S)//16%2)
                yield tag+' odd digit',problem(correction,rows+[(-pi,-8),(D,240),(-D,-240)]),128

def coordinates():
    y=np.arange(256)
    cnt=lambda x:np.bitwise_count(x).astype(int)
    u=1^(cnt(y&7)&1)
    a=(y<<1)^((cnt(y)&1)<<9)^(1022*u)
    out=np.concatenate([a,a^1009,a^1022,a^1009^1022])
    assert len(set(out))==1024 and np.array_equal(e[out],x>>8)
    assert all(int(out[j]^out[j^i])==int(out[0]^out[i]) for i in 1<<np.arange(10) for j in x)
    return out

def geometry():
    y=x%256
    w=np.bitwise_count(y).astype(int)
    A=((w<=2)|(w>=7)).astype(int)
    Q=(w+1)//2%2
    T=np.bitwise_count(y&7).astype(int)//2%2
    Y=coordinates()
    f=x>>8&1
    v=x>>9
    assert np.array_equal((r[Y]<0)*1,Q^f^v^(f*v)^(np.bitwise_count(y&7).astype(int)%2))
    assert np.array_equal(B[Y],A^(f*(1^T^(np.bitwise_count(y&7).astype(int)%2)))^
                          (f*v*(Q^1^(np.bitwise_count(y&7).astype(int)%2))))
    W=A^B[Y]
    for j in range(4):
        u=np.tile(W[256*j:256*j+256],4)
        top=mob(u)%2
        assert not top[np.bitwise_count(x)>2].any()
        h=0
        sq=0
        for k in np.flatnonzero(top*(np.bitwise_count(x)==2)):
            term=((y&k)==k)*1
            sq ^= h*term
            h ^= term
        z=np.tile(E[Y][256*j:256*j+256],4)
        high=mob(z^((y==0)*1)^((A^Q)*u)^sq)%2
        assert not high[np.bitwise_count(x)>=4].any()
    # Verify the two final possibilities after the moment comparison.
    M=((x>>8)==1)*1
    L=((x>>8)==3)*1
    D=A^(f*(Q^T))
    pi=np.isin(y,[3,5,6])*f+((1-f)*(y==0))
    assert D.sum()==240 and pi.sum()==8
    zodd=d[Y]-2*L
    for shift in (0,256):
        xodd=r[Y]*(1-2*M)*(1-4*D[x^shift]+8*pi[x^shift])
        assert np.array_equal(abs(wh(xodd)),abs(wh(zodd)))
        for a in (xodd,zodd):
            assert Counter(abs(wh(a)))=={0:1012,512:12}
            assert max(abs(a))<=7
    print('Coordinates, four section identities and final spectra verified')

if __name__=='__main__':
    geometry()
    certs=json.loads(Path(__file__).with_name('balanced572.json').read_text())
    for t in range(4):
        checks=list(trials(t))
        assert len(checks)==len(certs[t])
        for (name,data,b),cert in zip(checks,certs[t]):
            z=verify(data,cert)
            assert z<cert[0]*b,(t,name,z,b)
        print('M on label',t,'integer certificates verified',len(checks))
