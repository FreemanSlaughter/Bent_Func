"""Verify certificates for bal548.md using NumPy and integer arithmetic."""
from check_bal10 import wh, arrays,product,verify
import numpy as np
from functools import cache
x=np.arange(1024)
e=x%64;y=x//64
ec=np.bitwise_count(e).astype(int)
yc=np.bitwise_count(y).astype(int)
L=np.isin(ec,[0,1,4,5]).astype(int)
delta=np.isin(ec,[1,4,6]).astype(int)
S=L-2*delta
Q=(yc+1)//2%2
A=(y==0).astype(int)
B=A^L*Q^delta
d=2*((yc+1)//2)-3
R=(1-2*(L^Q))
T1=-(1-2*(Q^L))*S
G=R*d+2*T1;G1=R*d-2*T1
assert (B.sum(),(B^L).sum())==(232,316)
assert not np.any((G-1-4*B)%8+(G1-1-4*(B^L))%8)
assert abs(wh(d)).sum()==3072 and abs(wh(S)).sum()==2048
@cache
def model():
 st=[]
 for M in [0,1]:
  for D in [0,1]:
   for a,i in product(range(-18,19,4),range(-16,17,4)):
    if (a-2+4*(D^M))%8 or (i-4*D)%8:continue
    u,v=a-i,a+i
    P=((v-2+4*M)//8)%2
    st.append(dict(M=M,vv=((v-2+4*M)//16)%2,pi=((a-2+4*(D^M))//8)%2,D=D,P=P,DP=D^P,u=u,v=v,s=u*u,b=v*v,origin=int(i==0),a=a,i=i))
  for D,J,K in sorted(set(zip(B[L==M],G[L==M],T1[L==M]))):
   for a,b in product(range(-15+4*D,18,8),range(-15+4*(M^D),18,8)):
    c,l=a+b,a-b
    P=((l-4*M)//8)%2
    V=(a-J)//8%2
    V1=(b-J+4*K)//8%2
    st.append(dict(Z=1,M=M,ll=(l//16)%2,D=D,G=J,K=K,V=V,V1=V1,cost=V*(1-D)+V1*(1-(D^M)),diff=V^V1,P=P,DP=D^P,c=c,l=l,s=c*c,b=l*l,os=c*c,ot=l*l))
 t=arrays(st);Z=t['Z'];X=1-Z;M=t['M'];rows=[]
 def add(a,b):rows.append((a,int(b)))
 def eq(a,b):add(a,b);add(-a,-b)
 def ab(a,b):add(a,b);add(-a,b)
 eq(t['s'],1024**2);eq(t['b'],1024**2)
 for s in (-1,1):
  add(s*t['v'],1024)
  add(t['c']+s*t['u'],32768)
  add(s*32*t['u']+t['os'],1024**2)
 add(32*t['c']-t['os'],0);add(-t['origin'],-1)
 for j in range(2):
  for n in [0,1]:
   h=((M==j)&(Z==n)).astype(int)
   m1=28 if j else 36
   eq(h,16*m1)
   for name in ['D','DP']:
    add(-t[name]*h,-m1);add(t[name]*h,15*m1)
 ab((1-2*M)*t['v'],8192)
 for k in ['u','c','l']:
  ab((1-2*M)*t[k],4096)
 for j,B0,G0,K0 in sorted(set(zip(L,B,G,T1))):
  eq(Z*(M==j)*(t['D']==B0)*(t['G']==G0)*(t['K']==K0),np.count_nonzero((L==j)&(B==B0)&(G==G0)&(T1==K0)))
 for key in ('l','c'):
  ab(t['K']*t[key],2048);ab((t['G']-2*t['K'])*t[key],3072)
 t['DX']=t['D']*X;t['DPX']=t['DP']*X;t['PX']=t['P']*X;t['PZ']=t['P']*Z
 t['H']=t['PZ']*(1-M);t['H1']=t['PZ']*M
 t['Vout']=t['V']*(1-M)
 t['PXout']=t['PX']*(1-M)
 t['N']=t['vv']*(1-t['P'])*X
 t['Np']=t['ll']*(1-M)*Z*(1-t['P'])

 add(-t['PX'],-128)
 return rows,t

from pathlib import Path
import json
def anf(a):
    z=a.copy()
    for i in range(z.size.bit_length()-1):
        p=z.reshape(-1,2,1<<i)
        p[:,1]^=p[:,0]
    return z

def sq(a):
    edges=list(map(int,np.flatnonzero(anf(a)*(np.bitwise_count(x)==2))))
    b=np.zeros_like(x)
    for i in edges:
        for j in edges:
            if i<j and not (i&j):
                b^=(x&(i|j))==(i|j)
    return b

def identities():
    S0=delta^L
    E=((G-1+4*B)//8)%2
    high=np.bitwise_count(x)>3
    for r in range(64):
        C=S0[x^r]
        for b in (0,1):
            q=Q^L[x^r]^b
            U=A^C^q*L^B
            assert np.all(anf(U)[np.bitwise_count(x)>2]==0)
            p=E^(B^q)*U^sq(U)^(1^q)*(C^L*(U^B))
            assert not anf(p^A*C)[high].any()
    f=np.vstack([(x[:64] & j)==j for j in range(64) if j.bit_count()==2])
    # The minimum weight of S0 + quadratic is 8. All other choices weigh >=14.
    for i in range(0,32768,1024):
        g=((np.arange(i,i+1024)[:,None]>>np.arange(15))&1)@f%2
        a=(1-2*(S0[:64]^g))
        for j in range(6):
            u=a.reshape(-1,2,1<<j)
            v=u[:,0].copy()
            u[:,0]+=u[:,1]
            u[:,1]=v-u[:,1]
        assert abs(a[np.arange(i,i+1024)>0]).max()<=36
        if i==0: assert max(abs(a[0,1:]))<=8 and a[0,0]==48
        if i==31744: assert abs(a[-1]).max()==20

rows,t=model()
Z=t['Z']
tv=t['V']+t['V1']
TYPES=sorted(set(zip(L,B,G,T1)))
truth=np.array([(L==l)*(B==b)*(G==g)*(T1==k) for l,b,g,k in TYPES],int)
state=np.array([(t['M']==l)*(t['D']==b)*(t['G']==g)*(t['K']==k)*Z for l,b,g,k in TYPES],int)

def fix(v0,v1):
    cnt=[truth@v0,truth@v1,truth@(v0^v1)]
    row=[]
    for pr,vals in zip([t['V'],t['V1'],t['diff']],cnt):
        for tb0,n in zip(state,vals):
            row.extend([(tb0*pr,n),(-tb0*pr,-n)])
    return row

from itertools import permutations
from check_vary544 import spaces

def tables():
    # Coordinate permutations of the seven nonzero points of S0.
    circuit=[1,2,4,8,16,32,63]
    words=[]
    bits=(np.arange(64)>>np.arange(6)[:,None])&1
    for w in permutations(circuit):
        idx=np.zeros(64,dtype=int); tab=np.zeros(64,dtype=int)
        for i in range(6):
            idx^=bits[i]*circuit[i];tab^=bits[i]*w[i]
        arr=np.zeros(64,dtype=int);arr[idx]=tab
        assert np.array_equal(np.sort(arr[circuit]),np.sort(circuit))
        tr=arr[np.arange(64)^63]^63
        assert np.array_equal(L[:64][tr],L[:64])
        assert np.array_equal(delta[:64][tr],delta[:64])
        words.append(arr)
    return np.array(words)

def whn(a):
 a=a.copy()
 k=1
 while k<a.shape[-1]:
    u=a.reshape(-1,2,k);x=u[:,0].copy()
    u[:,0]+=u[:,1];u[:,1]=x-u[:,1]
    k*=2
 return a
def reps():
 T=tables(); seen=set()
 for F in spaces(6,3):
    if F in seen:continue
    seen.update(tuple(r) for r in np.unique(np.sort(T[:,F],1),axis=0))
    yield F
 assert len(seen)==1395
def costs(F):
    C=np.array(F);basis=C[[1,2,4]].tolist()
    for j in (1,2,4,8,16,32):
        if j not in C:
            basis.append(j)
            C=np.r_[C,C^j]
    assert len(C)==64
    m=np.arange(16)
    mask=(np.arange(32)[:,None] & (m+16))
    a=np.bitwise_count(mask)%2
    a=a.astype(int)
    u=np.arange(32768)
    g=a[u%32]^ (2*a[(u>>5)%32])^(4*a[(u>>10)%32])
    for batch in np.array_split(np.arange(32768),32):
        addr=C.reshape(8,8)[g[batch]]+64*m[None,:,None]
        addr=addr.reshape(-1,128)
        l=L[addr]; b=B[addr]
        off=((1-l)*(1-2*b)).sum(1)
        on=whn(l*(1-2*b))
        val=(128+off[:,None]-abs(on))//2
        ii,jj=np.where(val<=55)
        assert np.all(off[ii]>=0)
        yield batch[ii],jj,(on[ii,jj]>0).astype(int),addr[ii],val[ii,jj]

@cache
def instances():
    out=[]
    n=0
    for F in reps():
        for m,f,s,addr,b in costs(F):
            if not len(m):
                continue
            assert set(f) in ({7,15,23,39,71,127},{0,8,16,32,64,120})
            assert np.all(s==s[0]) and np.all(b==46) and len(m)==6
            assert np.all(addr.reshape(6,16,8)%64==addr[0,:8])
            n+=len(m)
            for j in np.where(f<=15)[0]:
                z=(np.bitwise_count(f[j]&np.arange(128))%2)^s[j]
                v0=np.isin(x,addr[j,z==0]).astype(int)
                v1=np.isin(x,addr[j,z==1]).astype(int)
                out.append((v0,v1))
    assert n==12 and len(out)==4
    return out

def types(j):
    if j<0:
        return truth,state
    v0,v1=instances()[j]
    tr=np.vstack([truth*((v0+2*v1)==i) for i in range(3)])
    st=np.vstack([state*((t['V']+2*t['V1'])==i) for i in range(3)])
    nz=tr.sum(1)>0
    return tr[nz],st[nz]

def bounds():
    yield [],tv,203
    yield [],t['PX'],232
    yield [],t['cost'],60
    yield [],t['pi'],117
    # wt pi >=8 by its y parity
    b0=[(-t['pi'],-8)]
    yield b0+[(tv,128),(-tv,-128)],t['cost'],56
    for p in [[(-tv,-192)],[(-t['PX'],-224),(tv,0)],[(-t['PX'],-224),(tv,128),(-tv,-128)]]:
        for obj,lim in [(t['pi'],10),(-t['DX'],-176),(t['DX'],848)]:
            yield b0+p,obj,lim
    # V nonzero, wt V=128 and z-invariant
    for word in [A,np.isin(e,[0,31,32,63]).astype(int),np.isin(e,[1,2,60,63]).astype(int)]:
        for obj,lim in [(t['pi'],10),(-t['DX'],-176),(t['DX'],848)]:
            yield b0+fix(word,word),obj,lim
    yield b0+[(tv,128),(-tv,-128),(-t['PX'],-176)],t['cost'],29
    for a,b in instances():
        yield fix(a,b),t['pi'],8
    v0=b0+[(tv,0)]
    yield v0,(3-2*t['P'])*t['pi'],115
    yield v0,(1-t['P'])*t['pi'],35

def extra(c):
    j,ch,mask=c
    tr,st=types(j)
    assert ch in ('c','l') and len(mask)==len(tr)+1
    assert all(isinstance(i,int) and abs(i)<10**7 for i in mask) and mask[-1]>=0
    coef=np.array(mask[:-1])@st
    spec=wh((np.array(mask[:-1])@tr)*R)
    cost=t['os' if ch=='c' else 'ot']
    return (1024*coef*t[ch]-mask[-1]*cost,1024*np.maximum(abs(spec)-mask[-1],0).sum())

def run():
    identities()
    certs=json.loads(Path(__file__).with_name('bal548.json').read_text())
    cases=list(bounds())
    assert len(certs)==len(cases)
    for (new,obj,lim),(cuts,cert) in zip(cases,certs):
        for j,ch,mask in cuts:
            if j>=0:
                vv0,vv1=instances()[j]
                ref=fix(vv0,vv1)
                assert len(ref)==len(new)
                for (a,b),(c,d0) in zip(ref,new):
                    assert np.array_equal(a,c) and b==d0
        rr=rows+new+[extra(c) for c in cuts]
        u=verify((rr,obj,Z,[1024,1024]),cert)
        assert u<cert[0]*lim
        print('Upper bound',u//cert[0],'threshold',lim,'masks',len(cuts))

if __name__=='__main__':
    run()
