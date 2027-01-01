from check_bal10 import definitions, wh, arrays, product, verify
import numpy as np
from functools import cache
@cache
def model():
 st=[];B0,r,d,E=definitions(464)
 x=np.arange(1024);names=[]
 for M in [0,1]:
  for A in [0,1]:
   for a,i in product(range(-18,19,4),range(-16,17,4)):
    if (a-2+4*(A^M))%8 or (i-4*A)%8:continue
    u,v=a-i,a+i
    P=((v-2+4*M)//8)%2
    st.append(dict(M=M,vv=((v-2+4*M)//16)%2,pi=((a-2+4*(A^M))//8)%2,D=A,P=P,DP=A^P,u=u,v=v,s=u*u,b=v*v,origin=int(i==0),a=a,i=i))
  L=M
  m=np.array([int((int(z)%16).bit_count() in (0,3,4)) for z in x])
  for B,G in sorted(set(zip(B0[m==L],(r*d)[m==L]))):
   names.append((L,B,G))
   for a,b in product(range(-15+4*B,18,8),range(-15+4*(L^B),18,8)):
    c,l=a+b,a-b
    P=((l-4*L)//8)%2
    V=(a-G)//8%2
    st.append(dict(Z=1,M=M,ll=(l//16)%2,D=B,G=G,V=V,dtest=G*c,P=P,DP=B^P,c=c,l=l,s=c*c,b=l*l,os=c*c,ot=l*l))
 y=arrays(st);Z=y['Z'];X=1-Z;M=y['M'];rows=[]
 def add(a,b):rows.append((a,int(b)))
 def eq(a,b):add(a,b);add(-a,-b)
 def ab(a,b):add(a,b);add(-a,b)
 eq(y['s'],1024**2);eq(y['b'],1024**2)
 for s in (-1,1):
  add(s*y['v'],1024)
  add(y['c']+s*y['u'],32768)
  add(s*32*y['u']+y['os'],1024**2)
 add(32*y['c']-y['os'],0);add(-y['origin'],-1)
 for j in range(2):
  for n in [0,1]:
   x=((M==j)&(Z==n)).astype(int)
   m1=6 if j else 10
   eq(x,64*m1)
   for name in ['D','DP']:
    add(-y[name]*x,-8*m1);add(y[name]*x,56*m1)
 ab((1-2*M)*y['v'],4096)
 for k in ['u','c','l']:
  ab((1-2*M)*y[k],8192)
 for e,B,G in names:
  eq(Z*(M==e)*(y['D']==B)*(y['G']==G),np.count_nonzero((m==e)&(B0==B)&(r*d==G)))
 ab(y['dtest'],6144)
 y['DX']=y['D']*X;y['DPX']=y['DP']*X;y['PX']=y['P']*X;y['PZ']=y['P']*Z
 y['H']=y['PZ']*(1-M)
 y['Vout']=y['V']*(1-M)
 y['Voff']=y['Vout']*(1-y['D'])
 y['PXout']=y['PX']*(1-M)
 y['N']=y['vv']*(1-y['P'])*X
 y['Np']=y['ll']*(1-M)*Z*(1-y['P'])
 add(-y['DX'],-176)
 add(-y['PX'],-64)
 return rows,y
from check_r10pairs import rank, sq, gram
from pathlib import Path
from collections import Counter
from itertools import combinations
import json

def bounds():
 rows,y=model()
 def case(obj,b,R=()):
    return (rows+list(R),obj,y['Z'],[1024,1024]),b
 p,h=y['PX'],y['H']
 yield case(p,176)
 yield case(h,100)
 yield case(h,48,[(-p,-128)])
 T=[(-p,-128),(-h,-32)]
 yield case(y['V'],94,T)
 yield case(y['pi'],16,T)
 yield case(y['pi'],9,T+[(-y['Vout'],-40),(-y['V'],-64)])
 U=T+[(-y['pi'],-8)]
 yield case(-y['DX'],-465,U)
 yield case(y['DX'],530,U)
 yield case(-p*y['D'],-111,U)
 yield case(h,61,[(p,64),(h*y['D'],8)])
 U=[(p,64),(h,0),(-y['pi'],-8)]
 yield case(y['pi'],77,U)
 yield case(y['N'],54,U)
 yield case(y['Np'],70,U)

def coordinates():
 B,r,d,E=definitions(464)
 assert gram(tuple(sorted(sq([3,12,48])|{960})))==176
 for x in range(1024):
    e=x%16;u=x//16
    k=(u^(63*(e.bit_count()%2))).bit_count()
    A=int(k in (0,5,6));Q=(k+1)//2%2
    L=int(e.bit_count() in (0,3,4));S=int(e==15)
    assert B[x]==(A^L*Q^S)
    assert E[x]==A*(L*(Q^1)^S)
 for mask in range(1,16):
    for a in range(2):
        assert sum(((mask&i).bit_count()%2)^a for i in range(16) if i.bit_count() in (1,2))>=4
 e=[i for i in range(16) if i.bit_count() in (0,3,4)]
 assert all(a^b^c^d for a,b,c,d in combinations(e,4))

W=[x for x in range(64) if x.bit_count()==2]
I=[1<<i for i in range(6)]
ALL=(1<<15)-1
def dot(x,y):return (x&y).bit_count()%2
def parts(p):return {u for i,u in enumerate(W) if p>>i&1}
def star(X):return sum(1<<W.index(63^u) for u in X)
def xor(X):
 s=0
 for x in X:s^=x
 return s
def gramrows(p,f,T):
 # p is a graph, f is slope + 64 times the constant,
 # T is the mask dual to the extra fourth part.
 fac=[X for i,X in enumerate(W) if ((p^T)>>i&1)^dot(X,f)^(f>>6)]
 wt=p.bit_count()&1
 row=xor(parts(p))^(f&63)^(63*dot(f,63))
 return [wt+2*row]+[2*sum(x^i for x in fac if i&x)+(1+2*i)*dot(row,i) for i in I]

def tests():
 vals=[sum(1<<i for i,u in enumerate(W) if u&x==u) for x in range(64)]
 def signs(p,f):
    return np.array([1-2*(int(x.bit_count()in (0,5,6))^dot(x,f)^(f>>6)^dot(vals[x],p)) for x in range(64)])
 for f in range(1,64):
    a,b=(rank(gramrows(0,k,0)) for k in (f,f+64))
    assert min(a,b)>=2 and a+b>=8
 assert rank(gramrows(0,64,0))==6
 counts=Counter()
 for p in range(32768):
    if p.bit_count()%2: continue
    for z in [0,1]:
        f=xor(parts(p))+64*z
        T=p^sum(1<<i for i,x in enumerate(W) if dot(f,x)^z)
        assert not any(gramrows(p,f,T))
        V=T^star(sq(parts(p)))
        rr=rank([sum(x^i for x in parts(V) if i&x) for i in I])
        if rr>2: continue
        D=signs(p,f)
        w=(64-int(D.sum()))//2
        counts[rr,w]+=1
        if rr==2:
            if w==32:assert max(abs(wh(np.tile(D,16))[1:64]))<=24*16
        else:
            assert w<=24
            g=ALL^p
            t=star(sq(parts(g)))
            for k in range(128):
                if rank(gramrows(g,k,t))==1:
                    assert w<=16 and signs(g,k).sum()>=20
 print("Zeros by dual rank and section weight",sorted(counts.items()))

if __name__=='__main__':
 coordinates()
 certs=json.loads(Path(__file__).with_name('bal544.json').read_text())
 for (data,b),c in zip(bounds(),certs,strict=True):
    v=verify(data,c)
    print("Upper bound",v//c[0],"required below",b)
    assert v<b*c[0]
 tests()
